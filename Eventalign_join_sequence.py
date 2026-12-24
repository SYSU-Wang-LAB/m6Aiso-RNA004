import argparse
import sqlite3
import sys
import tempfile
import zlib
from contextlib import closing
from pathlib import Path
import binascii
import gzip
import io
import os
import re
import signal
import struct
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, ExitStack
from functools import lru_cache


def positive(value):
    value = int(value)
    if value <= 0:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return value

def compression_arg(parser):
    parser.add_argument('--level', type=int, choices=range(10), default=1,
                        metavar='0-9', help='Gzip compression level (default 1)')

@contextmanager
def source(path, track):
    if str(path) == '-':
        yield sys.stdin.buffer
        return
    with open(path, 'rb') as raw:
        track.append(raw)
        if raw.peek(2)[:2] == b'\x1f\x8b':
            with gzip.GzipFile(fileobj=raw) as gz, io.BufferedReader(gz, 256 * 1024) as f:
                yield f
        else:
            yield raw

@contextmanager
def output(filename, *inputs):
    """Publish a completed regular file only after a successful close."""
    if str(filename) == '-':
        yield sys.stdout.buffer
        return
    dest = Path(filename)
    if any(dest.resolve() == Path(p).resolve() for p in inputs if p and str(p) != '-'):
        raise ValueError('Output path must differ from all inputs')
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(dest.parent)) as tmp:
        staged = Path(tmp) / dest.name
        with open(staged, 'wb', buffering=512 * 1024) as f:
            yield f
        os.replace(str(staged), str(dest))

def fields(line):
    return line.rstrip(b'\r\n').split(b'\t')

def indices(header, *choices):
    def locate(names):
        for name in names.split('/'):
            if name.encode() in header:
                return header.index(name.encode())
        raise ValueError('Missing TSV column: ' + names)
    return tuple(locate(c) for c in choices)

def _deflate_block(data, level):
    """An independent byte-aligned part of one standard gzip stream."""
    encoder = zlib.compressobj(level, zlib.DEFLATED, -zlib.MAX_WBITS)
    return encoder.compress(data) + encoder.flush(zlib.Z_SYNC_FLUSH)

class _OrderedWriter:
    """Bounded FIFO of compression jobs. The calling thread writes in order."""

    def __init__(self, dest, pool, threads, level):
        self.dest = dest
        self.pool = pool
        self.level = level
        self.limit = threads + 1
        self.jobs = deque()
        self.crc = self.size = self.written = 0
        if pool is not None:
            self.write(b'\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff')

    def write(self, data):
        self.dest.write(data)
        self.written += len(data)

    def submit(self, data):
        if not data:
            return
        if self.pool is None:
            self.write(data)
            return
        while self.jobs and (len(self.jobs) >= self.limit or self.jobs[0].done()):
            self.write(self.jobs.popleft().result())
        self.jobs.append(self.pool.submit(_deflate_block, data, self.level))
        # Calculate CRC in input order. Never modify data after submission.
        self.crc = zlib.crc32(data, self.crc)
        self.size += len(data)

    def finish(self):
        if self.pool is not None:
            while self.jobs:
                self.write(self.jobs.popleft().result())
            # One final empty DEFLATE block and the gzip CRC32/ISIZE trailer.
            self.write(zlib.compressobj(self.level, zlib.DEFLATED, -15).flush())
            self.write(struct.pack('<II', self.crc, self.size & 0xffffffff))
        self.dest.flush()


@lru_cache(maxsize=32)
def page(number):
    start = number * 1024
    offsets = [0]
    buf = bytearray()
    for value in range(start, start + 1024):
        buf.extend(str(value).encode())
        buf.append(59)
        offsets.append(len(buf))
    return bytes(buf), offsets

def contiguous(raw, start, n):
    at = 0
    while n:
        number, i = divmod(start, 1024)
        size = min(n, 1024 - i)
        data, index = page(number)
        expected = data[index[i]:index[i+size] - int(size == n)]
        if not raw.startswith(expected, at):
            return False
        at += len(expected)
        start += size
        n -= size
    return at == len(raw)

def aligned(bases, raw):
    # Remove insertion bases only when the corresponding field is exactly '.'.
    if b'.' not in raw:
        return bases, raw
    seq = bytearray()
    offset = begin = 0
    for m in re.finditer(rb'\.', raw):
        i = m.start()
        if (i and raw[i-1] != 59) or (i+1 < len(raw) and raw[i+1] != 59):
            raise ValueError('Invalid coordinate token')
        stop = begin + raw.count(b';', offset, i)
        seq.extend(bases[begin:stop])
        offset, begin = i + 2, stop + 1
    seq.extend(bases[begin:])
    return bytes(seq), raw.replace(b'.;', b'').rstrip(b'.;')


ALPHABET = b'ACGTN.*-acgtnUu'
DIGITS = b'0123456789abcde'
ENC = bytes.maketrans(ALPHABET, DIGITS)
DEC = bytes.maketrans(DIGITS, ALPHABET)
META = struct.Struct('<qI')

def encode(bases, raw):
    if len(bases) != raw.count(b';') + 1:
        raise ValueError('Different base and reference coordinate counts')
    seq, coords = aligned(bases, raw)
    if not seq:
        return b'E'
    start = int(coords.partition(b';')[0])
    if not contiguous(coords, start, len(seq)) or not -(1 << 63) <= start < (1 << 63):
        # Preserve gaps, reverse order, duplicates and original tie semantics.
        return b'Z' + zlib.compress(bases + b'\t' + raw, 1)
    meta = META.pack(start, len(seq))
    if seq.translate(None, ALPHABET):
        return b'B' + meta + seq
    return b'P' + meta + binascii.unhexlify((seq + (b'A' if len(seq) % 2 else b'')).translate(ENC))

def prepare(payload):
    if payload[:1] == b'Z':
        return fallback_window(payload[1:])
    if payload[:1] == b'E':
        return lambda p: b''
    start, n = META.unpack_from(payload, 1)
    seq = payload[1 + META.size:]
    if payload[:1] == b'P':
        seq = binascii.hexlify(seq).translate(DEC)[:n]

    def window(p):
        offset = p - 1 - start
        return seq[offset:offset+13] if 0 <= offset <= n-13 else b''
    return window

def build(db, src, cache_mb):
    db.execute('PRAGMA page_size=8192')
    db.execute('PRAGMA cache_size = -%d' % (cache_mb * 1024))
    db.execute('PRAGMA temp_store=FILE')
    # This database is private and disposable. Only the result file is published.
    db.execute('PRAGMA journal_mode=OFF')
    db.execute('PRAGMA synchronous=OFF')
    db.execute('CREATE TABLE reads (r BLOB, t BLOB, payload BLOB, PRIMARY KEY(r,t)) WITHOUT ROWID')
    cols = None
    def records():
        nonlocal cols
        for line in src:
            if line.isspace():
                continue
            row = fields(line)
            if row[0] == b'readname':
                cols = indices(row, 'readname', 'transcript_id', 'baseread', 'refposi')
                continue
            if cols is None:
                raise ValueError('Missing converted alignment header')
            r, t, b, p = cols
            yield row[r], row[t], encode(row[b], row[p])

    db.executemany('INSERT OR REPLACE INTO reads VALUES(?,?,?)', records())
    if cols is None:
        raise ValueError('No alignment header found')
    db.commit()

def fallback_window(payload):
    bases, raw = zlib.decompress(payload).split(b'\t')
    positions = raw.split(b';')
    if len(bases) != len(positions):
        raise ValueError('Different base and reference coordinate counts')
    coords = [(int(p), bases[i]) for i, p in enumerate(positions) if p != b'.']
    lookup = dict(coords)
    if len(lookup) != len(coords) or any(a[0] > b[0] for a, b in zip(coords, coords[1:])):
        # Preserve original order, early stop and stable sorting on unusual alignments.
        def slow_window(p):
            result = []
            for k, b in coords:
                if p-1 <= k <= p+11:
                    result.append((k, b))
                if k == p+11:
                    break
            result.sort(key=lambda pair: pair[0])
            return bytes(b for _, b in result)
        return slow_window

    def window(p):
        try:
            return bytes(lookup[k] for k in range(p-1, p+12))
        except KeyError:
            return b''
    return window

def joined_rows(db, src, counts=None):
    cursor = db.cursor()
    last = None
    window = None
    written = unmatched = partial = 0
    cols = None
    for line in src:
        if line.isspace():
            continue
        row = line.rstrip(b'\r\n')
        if row.startswith(b'chrom\t'):
            first = cols is None
            cols = indices(row.split(b'\t'), 'readname', 'transcript_id', 'transcript_position')
            r, t, p = cols
            limit = max(cols) + 1
            if first:
                yield (row + b'\tbase_calling_sequecne\n')
            continue
        if cols is None:
            raise ValueError('Missing signal header')
        parts = row.split(b'\t', limit)
        key = parts[r], parts[t]
        if key != last:
            last = key
            hit = cursor.execute('SELECT payload FROM reads WHERE r=? AND t=?', key).fetchone()
            window = prepare(hit[0]) if hit else None
        if window is None:
            unmatched += 1
            continue
        sequence = window(int(parts[p]))
        if len(sequence) == 13:
            yield (row + b'\t' + sequence + b'\n')
            written += 1
        else:
            partial += 1
    if cols is None:
        raise ValueError('No signal header found')
    if counts is not None:
        counts[:] = written, unmatched, partial

def progress(value):
    n = value * 30 // 100
    print('\r[' + '=' * n + ' ' * (30 - n) + '] %3d%%' % value,
          end='\n' if value == 100 else '', file=sys.stderr, flush=True)

def tracked(path, raw, offset, total, live):
    with source(path, raw) as src:
        if not live:
            yield from src
            return
        mark = 0
        for i, line in enumerate(src):
            if not i % 2048:
                value = min(99, (offset + raw[0].tell()) * 100 // total)
                if value > mark:
                    progress(value)
                    mark = value
            yield line

def stop(signum, frame):
    raise SystemExit(128 + signum)

def args_make(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('--signal', required=True, metavar='FILE',
                        help='Signal TSV, optionally gzipped, or - for stdin')
    parser.add_argument('--align', required=True, metavar='FILE',
                        help='Converted alignment TSV, optionally gzipped, or - for stdin')
    parser.add_argument('--output', required=True, metavar='FILE',
                        help='Joined TSV, .gz or .gzip file, or - for stdout')
    parser.add_argument('--cache', type=positive, default=16, metavar='MiB',
                        help='SQLite page cache target (default 16)')
    parser.add_argument('--threads', type=positive, default=2, metavar='N',
                        help='Gzip compression threads (default 2)')
    parser.add_argument('--tmpdir', metavar='DIR',
                        help='Parent directory for the temporary SQLite index')
    parser.add_argument('--progress', type=int, choices=(0, 1), default=1,
                        help='Show progress on stderr (1 on, 0 off, default 1)')
    compression_arg(parser)
    args = parser.parse_args(argv)
    if args.align == args.signal == '-':
        parser.error('Only one input can be stdin')
    return args

def main():
    a = args_make()
    inputs = a.align, a.signal
    if a.tmpdir:
        Path(a.tmpdir).mkdir(exist_ok=True, parents=True)
    gz = a.output.lower().endswith(('.gz', '.gzip'))
    total = offset = 0
    if '-' not in inputs and all(os.path.isfile(p) for p in inputs):
        offset, second = map(os.path.getsize, inputs)
        total = offset + second
    live = a.progress and total and sys.stderr.isatty()
    if live:
        progress(0)
    # Keep publication outside the SQLite lifetime. A failed job leaves any
    # existing destination alone, and never deletes the user's temp root.
    with output(a.output, *inputs) as dest:
        with tempfile.TemporaryDirectory(prefix='m6aiso-join-', dir=a.tmpdir) as temp:
            with closing(sqlite3.connect(str(Path(temp) / 'index.db'))) as db:
                with closing(tracked(inputs[0], [], 0, total, live)) as align:
                    build(db, align, a.cache)
                with closing(tracked(inputs[1], [], offset, total, live)) as src, ExitStack() as stack:
                    pool = stack.enter_context(ThreadPoolExecutor(max_workers=a.threads)) if gz else None
                    writer = _OrderedWriter(dest, pool, a.threads, a.level)
                    buf = bytearray()
                    counts = [0,0,0]
                    for line in joined_rows(db, src, counts):
                        buf.extend(line)
                        if len(buf) >= 512 * 1024:
                            writer.submit(buf)
                            buf = bytearray()
                    writer.submit(buf)
                    writer.finish()
    if a.progress:
        progress(100)
    if not counts[0] or counts[1] or counts[2]:
        print('Joined rows: %d, missing alignments: %d, incomplete windows: %d' % tuple(counts),
              file=sys.stderr)

if __name__ == '__main__':
    signal.signal(signal.SIGTERM, stop)
    main()
