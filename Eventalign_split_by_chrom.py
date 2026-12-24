#!/usr/bin/env python3
import argparse
import gzip
import io
import os
import re
import struct
import shutil
import time
import zlib
import sys
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

DEFAULT_CHROMS = ['chr' + str(i) for i in range(1, 23)] + ['chrX', 'chrY', 'chrM']
_TRANSCRIPT_ID_RE = re.compile(rb'transcript_id "([^"]+)"')
_INPUT_BUFFER = 256 * 1024


def _open_maybe_gzip(filename, mode='rt'):
    opener = gzip.open if str(filename).lower().endswith(('.gz', '.gzip')) else open
    return opener(filename, mode)


def annotation_fileread_from_gtf(gtf_filename, chroms=None, *, binary_keys=False):
    """Default public API returns str -> str. The CLI uses compact bytes keys."""
    selected = None if chroms is None else {c.encode(): c for c in chroms}
    shared = {}
    mapping = {}
    with _open_maybe_gzip(gtf_filename, 'rb') as raw:
        with io.BufferedReader(raw, buffer_size=_INPUT_BUFFER) as src:
            for line in src:
                # Avoid splitting exon, CDS and comment lines into nine objects.
                if line.startswith(b'#') or b'\ttranscript\t' not in line:
                    continue
                fields = line.split(b'\t', 8)
                if len(fields) != 9 or fields[2] != b'transcript':
                    continue
                match = _TRANSCRIPT_ID_RE.search(fields[8])
                if not match:
                    continue
                key = match.group(1)
                if not binary_keys:
                    key = key.decode()
                name = fields[0]
                if selected is None:
                    if name not in shared:
                        shared[name] = name.decode()
                    chrom = shared[name]
                else:
                    chrom = selected.get(name)
                # Keep last-entry-wins semantics, even for a later unselected contig.
                if chrom is None:
                    mapping.pop(key, None)
                else:
                    mapping[key] = chrom
    return mapping


class _Output:
    __slots__ = ('stream', 'buffer', 'last')

    def __init__(self, stream):
        self.stream = stream
        self.buffer = bytearray()
        self.last = None


class _Compressor:
    """Bound queued work and serialize writes to each gzip compressor."""

    def __init__(self, pool, limit):
        self.pool = pool
        self.limit = limit
        self.jobs = deque()

    def submit(self, output):
        if not output.buffer:
            return
        if self.pool is None:
            output.stream.write(output.buffer)
            output.buffer.clear()
            return
        if output.last is not None:
            output.last.result()
        while self.jobs and (len(self.jobs) >= self.limit or self.jobs[0].done()):
            self.jobs.popleft().result()
        # Transfer ownership; never mutate a bytearray used by a worker.
        output.last = self.pool.submit(output.stream.write, output.buffer)
        output.buffer = bytearray()
        self.jobs.append(output.last)

    def finish(self, outputs):
        for output in outputs:
            self.submit(output)
        while self.jobs:
            self.jobs.popleft().result()


def _route(src, mapping, outputs, compressor, limit, write_header, binary_keys):
    get = mapping.get
    prefixes = {c: c.encode() + b'\t' for c in outputs}
    find_output = outputs.get
    destinations = tuple(dict.fromkeys(outputs.values()))
    flush = compressor.submit
    # Cache the full first field including its tab, so e.g. tx1 != tx10.
    previous = None
    output = None
    for line in src:
        if previous is None or not line.startswith(previous):
            end = line.find(b'\t')
            if end == -1:
                continue
            tid = line[:end]
            if tid == b'contig':
                if write_header:
                    header = b'chrom\t' + line
                    if header[-1] != 10:
                        header += b'\n'
                    for dest in destinations:
                        dest.buffer.extend(header)
                        if len(dest.buffer) >= limit:
                            flush(dest)
                continue
            previous = line[:end + 1]
            chrom = get(tid if binary_keys else tid.decode())
            output = find_output(chrom)
            if output is not None:
                prefix = prefixes[chrom]
        if output is None:
            continue

        buf = output.buffer
        buf.extend(prefix)
        buf.extend(line)
        if line[-1] != 10:
            buf.append(10)
        if len(buf) >= limit:
            flush(output)
    compressor.finish(destinations)


def _validate_chroms(chroms):
    names = list(dict.fromkeys(chroms))
    if not names:
        raise ValueError('Select at least one chromosome.')
    for name in names:
        if not name or any(ch in name for ch in '/\\\t\r\n\0'):
            raise ValueError(f'Invalid chromosome name: {name!r}')
    return names


def _write_table(nanopolish_filename, mapping, chroms, write_header, compresslevel,
                 threads, buffer_kb, binary_keys, gtf_filename,
                 output_prefix):
    """Split mode stages every chromosome file next to its target."""
    if threads < 1 or buffer_kb < 1:
        raise ValueError('threads and buffer size must be positive integers.')
    if not 0 <= compresslevel <= 9:
        raise ValueError('compresslevel must be between 0 and 9.')
    targets = {c: Path(f'{output_prefix}.{c}.gz') for c in chroms}

    sources = {Path(nanopolish_filename).resolve()}
    if gtf_filename is not None:
        sources.add(Path(gtf_filename).resolve())
    for target in targets.values():
        if target.resolve() in sources:
            raise ValueError(f'Output would overwrite an input: {target}')
        if target.is_dir():
            raise ValueError(f'Output is a directory: {target}')

    with ExitStack() as staging:
        paths = {}
        if targets:
            parent = next(iter(targets.values())).parent
            parent.mkdir(parents=True, exist_ok=True)
            tmp = Path(staging.enter_context(TemporaryDirectory(dir=str(parent))))
            paths = {c: tmp / target.name for c, target in targets.items()}

        with ExitStack() as stack:
            raw = stack.enter_context(gzip.open(nanopolish_filename, 'rb'))
            src = stack.enter_context(io.BufferedReader(raw, buffer_size=_INPUT_BUFFER))
            streams = {k: stack.enter_context(gzip.open(path, 'wb', compresslevel=compresslevel))
                       for k, path in paths.items()}
            outputs = {c: _Output(streams[c]) for c in chroms}
            workers = min(threads, len(streams))
            pool = None
            if threads > 1:
                pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
            compressor = _Compressor(pool, 2 * workers)
            _route(src, mapping, outputs, compressor, buffer_kb * 1024,
                   write_header, binary_keys)
        # All workers have finished and all gzip footers have been written.
        for key, target in targets.items():
            os.replace(paths[key], target)


def split_nanopolish_by_chrom(nanopolish_filename, transcript2chrom_dict,
                              output_prefix, chroms, write_header, compresslevel,
                              threads=4, buffer_kb=128, *, binary_keys=False,
                              gtf_filename=None):
    """Backward-compatible Python entry point for the original split mode."""
    _write_table(nanopolish_filename, transcript2chrom_dict, _validate_chroms(chroms),
                 write_header, compresslevel, threads, buffer_kb, binary_keys,
                 gtf_filename, output_prefix=output_prefix)


def _positive(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError('expected a positive integer')
    return number


_MIB = 1024 * 1024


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


def _blocks(src, pool, limit, chunk):
    """Read ahead by at most one block. Cut only the optional trial short."""
    pending = pool.submit(src.read, chunk)
    total = 0
    tail = bytearray()
    while True:
        buf = pending.result()
        if not buf:
            if tail:
                yield [bytes(tail)], 0
            return
        total += len(buf)
        stop = limit and total >= limit
        if not stop:
            pending = pool.submit(src.read, chunk)
        lines = buf.split(b'\n')
        if len(lines) == 1:
            tail.extend(lines.pop())
        else:
            if tail:
                tail.extend(lines[0])
                lines[0] = bytes(tail)
            tail = bytearray(lines.pop())
        yield lines, len(buf)
        if stop:
            if len(buf) < chunk and tail:
                yield [bytes(tail)], 0
            return


def _bar(percent):
    filled = percent * 30 // 100
    bar = '=' * filled + ' ' * (30 - filled)
    print('\r[%s] %3d%%' % (bar, percent), end='\n' if percent == 100 else '',
          file=sys.stderr, flush=True)


def _trial_report(start, scanned, total, uncompressed, rows, matched, written, label):
    elapsed = max(time.monotonic() - start, 0.001)
    details = ''
    if total and scanned:
        fraction = min(1.0, scanned / total)
        details = (' %.2f%% of input | remaining ~%.2f h | total ~%.2f h | '
                   'projected output ~%.2f GB' %
                   (100 * fraction, elapsed * (1 / fraction - 1) / 3600,
                    elapsed / fraction / 3600, written / fraction / 1e9))
    print('[%s] %.2f s | %.1f MiB/s decoded | rows %d/%d matched | %.2f GB written%s'
          % (label, elapsed, uncompressed / _MIB / elapsed, matched, rows,
             written / 1e9, details), file=sys.stderr, flush=True)


def _single(src_path, mapping, chroms, header, level, threads, buffer_kb,
            target, gtf, progress, trial_mb):
    pipe = str(target) == '-'
    gz = not pipe and str(target).lower().endswith(('.gz', '.gzip'))
    path = Path(target)
    if not pipe:
        if path.resolve() in (Path(src_path).resolve(), Path(gtf).resolve()):
            raise ValueError('Output path must not overwrite input or annotation')
        if path.exists() and not path.is_file():
            raise ValueError('Output must be a regular file or -')
        path.parent.mkdir(parents=True, exist_ok=True)
    if trial_mb and pipe:
        raise ValueError('Trial mode needs a destination filename, not stdout')
    # The GTF parser already restricts the mapping to selected chromosomes.
    prefixes = {c: c.encode() + b'\t' for c in chroms}
    block_bytes = buffer_kb * 1024
    trial = trial_mb * _MIB
    if trial:
        free = shutil.disk_usage(str(path.parent)).free
        print('Free space at destination: %.2f GB' % (free / 1e9), file=sys.stderr)
    with ExitStack() as staging:
        if not pipe:
            tmp = staging.enter_context(TemporaryDirectory(dir=str(path.parent)))
            staged = Path(tmp) / path.name
        with ExitStack() as stack:
            if str(src_path) == '-':
                raw, total = sys.stdin.buffer, 0
                src = raw  # plain TSV on stdin
            else:
                raw = stack.enter_context(open(src_path, 'rb', buffering=_MIB))
                total = os.fstat(raw.fileno()).st_size
                if raw.peek(2)[:2] == b'\x1f\x8b':
                    src = stack.enter_context(gzip.GzipFile(fileobj=raw, mode='rb'))
                elif str(src_path).lower().endswith(('.gz', '.gzip')):
                    raise ValueError('Expected gzip input, missing gzip header')
                else:
                    src = raw
            dest = sys.stdout.buffer if pipe else stack.enter_context(open(staged, 'wb', buffering=_MIB))
            reader = stack.enter_context(ThreadPoolExecutor(max_workers=1))
            pool = stack.enter_context(ThreadPoolExecutor(max_workers=threads)) if gz else None
            writer = _OrderedWriter(dest, pool, threads, level)
            start = last = time.monotonic()
            percent = 0
            goal = trial or total
            live = progress and goal and sys.stderr.isatty()
            if live:
                _bar(0)
            previous = prefix = None
            rows = matched = decoded = 0
            buf = bytearray()
            get = mapping.get
            for lines, size in _blocks(src, reader, trial, _MIB):
                decoded += size
                for line in lines:
                    if previous is None or not line.startswith(previous):
                        i = line.find(b'\t')
                        if i == -1:
                            continue
                        tid = line[:i]
                        if tid == b'contig':
                            if header:
                                buf.extend(b'chrom\t' + line + b'\n')
                            continue
                        previous = line[:i+1]
                        prefix = prefixes.get(get(tid))
                    rows += 1
                    if prefix is None:
                        continue
                    matched += 1
                    buf.extend(prefix)
                    buf.extend(line)
                    buf.append(10)
                if len(buf) >= block_bytes:
                    writer.submit(buf)
                    buf = bytearray()
                if live and time.monotonic() - last >= progress:
                    scanned = decoded if trial else raw.tell()
                    value = min(99, scanned * 100 // goal)
                    if value > percent:
                        _bar(value)
                        percent = value
                    last = time.monotonic()
            writer.submit(buf)
            writer.finish()
            if trial:
                scanned = raw.tell() if total else 0
        if not pipe and not trial:
            os.replace(staged, path)
    if progress:
        _bar(100)
    if trial:
        _trial_report(start, scanned, total, decoded, rows, matched,
                      writer.written, 'trial, output discarded')
    if rows and not matched:
        print('Warning: no data rows matched. Check IDs, versions and --chroms.',
              file=sys.stderr)


def args_make(argv=None):
    parser = argparse.ArgumentParser(
        allow_abbrev=False,
        description='Map eventalign signals to chromosomes using a GTF file.')
    parser.add_argument('-i', '--input', required=True,
                        metavar='FILE', help='Eventalign input (gzip required for --prefix)')
    parser.add_argument('-g', '--gtf', required=True,
                        metavar='FILE', help='Annotation file (.gtf or .gtf.gz)')

    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument('--output', metavar='FILE',
                        help='Write one TSV or gzip file, or use - for stdout')
    target.add_argument('-o', '--prefix', metavar='PREFIX',
                        help='Split into <prefix>.<chrom>.gz files')

    parser.add_argument('--header', choices=['True', 'False'], default='True',
                        help='Keep the input header (default True)')
    parser.add_argument('--chroms', metavar='LIST',
                        help='Chromosomes to keep, e.g. chr1,chr2,chrX')
    parser.add_argument('--level', type=int, choices=range(10),
                        default=1, metavar='0-9', help='Gzip compression level (default 1)')
    parser.add_argument('-t', '--threads', type=_positive, default=4, metavar='N',
                        help='Compression threads (default 4)')
    parser.add_argument('--buffer', type=_positive, metavar='KiB',
                        help='Output buffer (default 1024 for --output, 128 for --prefix)')
    parser.add_argument('--progress', type=int, default=1, metavar='SEC',
                        help='Refresh interval for --output (default 1, 0 disables it)')
    parser.add_argument('--preview', type=_positive, default=0, metavar='MiB',
                        help='Test --output on decoded input without saving')

    return parser.parse_args(argv)


def main(argv=None):
    args = args_make(argv)
    if args.chroms:
        chroms = _validate_chroms(c.strip() for c in args.chroms.split(',') if c.strip())
    else:
        chroms = None if args.output is not None else DEFAULT_CHROMS
    mapping = annotation_fileread_from_gtf(args.gtf, chroms, binary_keys=True)
    if not mapping:
        raise ValueError('No matching transcript entries in GTF')
    if chroms is None:
        chroms = _validate_chroms(sorted(set(mapping.values())))
    if args.progress < 0:
        raise ValueError('--progress must be nonnegative')
    if args.output is not None:
        return _single(args.input, mapping, chroms, args.header == 'True',
                       args.level, args.threads, args.buffer or 1024, args.output,
                       args.gtf, args.progress, args.preview)
    if args.preview:
        raise ValueError('--preview requires --output')
    _write_table(args.input, mapping, chroms, args.header == 'True',
                 args.level, args.threads, args.buffer or 128, True, args.gtf,
                 output_prefix=args.prefix)


if __name__ == '__main__':
    try:
        main()
    except (OSError, EOFError, ValueError, zlib.error) as exc:
        raise SystemExit(f'\nError: {exc}')

