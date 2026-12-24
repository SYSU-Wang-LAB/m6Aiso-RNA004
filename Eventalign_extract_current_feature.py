#!/usr/bin/env python3
import argparse
import gzip
import io
import os
import sys
import tempfile
from bisect import bisect_right
from collections import defaultdict, deque
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import struct
from contextlib import contextmanager
from functools import lru_cache
from itertools import accumulate
from pathlib import Path

if __name__ == '__main__':
    # Small element-wise operations need no nested BLAS worker pools.
    for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
        os.environ[key] = '1'

import numpy as np

def positive(value):
    value = int(value)
    if value <= 0:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return value

def compression_arg(parser):
    parser.add_argument('--level', type=int, choices=range(10), default=1,
                        metavar='0-9', help='Gzip compression level (default 1)')

@contextmanager
def source(path, track=None):
    if str(path) == '-':
        yield sys.stdin.buffer
        return
    with open(path, 'rb') as raw:
        if track is not None and raw.seekable():
            track.append(raw)
        if raw.peek(2)[:2] == b'\x1f\x8b':
            with gzip.GzipFile(fileobj=raw) as gz, io.BufferedReader(gz, 256 * 1024) as f:
                yield f
        else:
            yield raw

@contextmanager
def output(filename, level, *inputs):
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
        if dest.suffix.lower() in ('.gz', '.gzip'):
            stream = gzip.open(staged, 'wb', compresslevel=level)
        else:
            stream = open(staged, 'wb')
        with stream, io.BufferedWriter(stream, 256 * 1024) as f:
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

def build_index(f):
    index = {}
    name = None
    total = offset = bases = width = previous = 0
    for raw in f:
        if raw.startswith(b'>'):
            if name is not None:
                index[name] = total, start, bases, width
            name = raw[1:].split()[0]
            if name in index:
                raise ValueError('Duplicate FASTA contig: %r' % name)
            start = offset + len(raw)
            total = bases = 0
        else:
            n = len(raw.rstrip(b'\r\n'))
            if not n or name is None:
                raise ValueError('Expected regular FASTA without empty lines')
            if not bases:
                bases, width = n, len(raw)
            elif previous != width or n > bases:
                raise ValueError('FASTA wrapping must be fixed within each contig')
            total += n
            previous = len(raw)
        offset += len(raw)
    if name is not None:
        index[name] = total, start, bases, width
    return index

@contextmanager
def genome(path, cache_mb=32, tmpdir=None, workers=1):
    """Return a 0-based end-exclusive subsequence function."""
    page = 65536
    with open(path, 'rb') as raw:
        compressed = raw.read(2) == b'\x1f\x8b'
        raw.seek(0)
        with tempfile.TemporaryFile(dir=tmpdir) if compressed else raw as f:
            fai = Path(str(path) + '.fai')
            if compressed:
                with source(path) as inp:
                    for block in iter(lambda: inp.read(1024 * 1024), b''):
                        f.write(block)
                f.seek(0)
            if not compressed and fai.is_file() and fai.stat().st_mtime >= Path(path).stat().st_mtime:
                with fai.open('rb') as lines:
                    index = {row[0]: tuple(map(int, row[1:5])) for row in
                             (line.split() for line in lines)}
            else:
                index = build_index(f)

            @lru_cache(maxsize=(cache_mb * 16) // workers)
            def block(chrom, number):
                length, offset, bases, width = index[chrom]
                start = number * page
                size = min(page, length - start)
                row, col = divmod(start, bases)
                at = offset + row * width + col
                nbytes = size + ((col + size - 1) // bases) * (width - bases)
                if hasattr(os, 'pread'):
                    raw_data = os.pread(f.fileno(), nbytes, at)
                else:
                    f.seek(at)
                    raw_data = f.read(nbytes)
                seq = raw_data.replace(b'\n', b'').replace(b'\r', b'')
                if len(seq) != size:
                    raise ValueError('Check FASTA index and line lengths for %r' % chrom)
                return seq

            def fetch(chrom, start, end):
                if chrom not in index:
                    raise ValueError('Missing reference contig %r' % chrom)
                if start < 0 or end > index[chrom][0]:
                    return b''
                number, col = divmod(start, page)
                seq = block(chrom, number)
                if col + end - start > page:
                    return seq[col:] + block(chrom, number + 1)[:col + end - start - page]
                return seq[col:col + end - start]
            try:
                yield fetch
            finally:
                block.cache_clear()

HEADER = (b'chrom\tgenome_position\tgenome_motif\tstrand\ttranscript_id\ttranscript_position'
          b'\treadname\tup_and_down_sequecne\tmean\tstdv\tlength\tskew\tkurtosis\tmedian'
          b'\tquantile_25\tquantile_75\tmax\tmin\n')
COMPLEMENT = bytes.maketrans(b'ACGTN', b'TGCAN')

def transcripts(path, chroms=None):
    annotation = {}
    chrom_names = {}
    with source(path) as src:
        for line in src:
            if not line.strip() or line.startswith((b'#', b'trans_id\t', b'name\t')):
                continue
            row = fields(line)
            if chroms and row[1] not in chroms:
                continue
            chrom = chrom_names.setdefault(row[1], row[1])
            starts, ends = (tuple(map(int, s.rstrip(b',').split(b','))) for s in row[8:10])
            if (not starts or len(starts) != len(ends) or len(starts) != int(row[7])
                    or row[2] not in (b'+', b'-')
                    or any(a >= b for a, b in zip(starts, ends))):
                raise ValueError('Invalid GenePred entry %r' % row[0])
            cumulative = tuple(accumulate(b - a for a, b in zip(starts, ends)))
            packed = struct.pack('<%dQ' % (len(starts) * 2), *(starts + cumulative))
            annotation[row[0].split(b'.')[0]] = chrom, row[2], packed
    if not annotation:
        raise ValueError('No matching GenePred transcripts')
    return annotation

def locate(pos, strand, starts, cumulative):
    # Original offset conventions include the terminal exon end.
    relative = pos if strand == b'+' else cumulative[-1] - pos
    if not 0 <= relative <= cumulative[-1]:
        raise ValueError('Transcript coordinate out of bounds: %d' % pos)
    i = min(bisect_right(cumulative, relative), len(starts) - 1)
    offset = relative - (cumulative[i-1] if i else 0)
    return starts[i] + offset + (4 if strand == b'+' else -5)

def groups(src):
    key = None
    data = {}
    header = False
    for line in src:
        if line.isspace() or line.startswith(b'#'):
            continue
        row = fields(line)
        if row[0] == b'contig' or row[:2] == [b'chrom', b'contig']:
            tx, pos, kmer, rn, mean, sd, length, model, samples = indices(
                row, 'contig', 'position', 'reference_kmer', 'read_index/read_name',
                'event_level_mean', 'event_stdv', 'event_length', 'model_kmer', 'samples')
            header = True
            continue
        if not header:
            raise ValueError('Expected an eventalign header (contig or chrom + contig)')
        group = row[rn], row[tx]
        if group != key:
            if data:
                yield key, data
            data = {}
            key = group
        if row[kmer] != row[model]:
            continue
        p = int(row[pos])
        if p in data:
            data[p][4].append(row[samples])
            data[p][3] += float(row[length])
        else:
            data[p] = [row[kmer], row[mean], row[sd], float(row[length]), [row[samples]]]
    if not header:
        raise ValueError('No eventalign header')
    if data:
        yield key, data

def format_values(values):
    return tuple(str(float('%.4g' % x)).encode() for x in values)

def moments(x):
    """Biased skewness and Fisher excess kurtosis, sharing central moments."""
    with np.errstate(all='ignore'):
        mean = x.mean(axis=1)
        centered = x - mean[:, None]
        squares = centered * centered
        m2 = squares.mean(axis=1)
        zero = m2 <= (np.finfo(np.float64).eps * mean)**2
        centered *= squares
        m3 = centered.mean(axis=1)
        squares *= squares
        m4 = squares.mean(axis=1)
        skew = np.where(zero, np.nan, m3 / m2**1.5)
        kurt = np.where(zero, np.nan, m4 / m2**2.0 - 3.0)
    return mean, m2, skew, kurt

def statistics(data, positions):
    # No padding. Keep raw byte strings until their sample-count bucket runs.
    buckets = defaultdict(list)
    result = {}
    for p in positions:
        parts = data[p][4]
        raw = parts[0] if len(parts) == 1 else b','.join(parts)
        buckets[raw.count(b',') + 1].append((p, raw))
    for length, items in buckets.items():
        x = np.empty((len(items), length), dtype=np.float64)
        for j, (_, raw) in enumerate(items):
            x[j] = list(map(float, raw.split(b',')))
        means, variances, skew, kurt = moments(x)
        hi, lo = x.max(axis=1), x.min(axis=1)
        q25, median, q75 = np.quantile(x, [0.25, 0.5, 0.75], axis=1, overwrite_input=True)
        for j, (p, _) in enumerate(items):
            _, mean, sd, duration, parts = data[p]
            if len(parts) > 1:
                mean, sd = means[j], np.sqrt(variances[j])
            result[p] = format_values((float(mean), float(sd), duration, skew[j], kurt[j],
                                       median[j], q25[j], q75[j], hi[j], lo[j]))
    return result

def signal_rows(src, annotation, fetch, radius=2, batch_size=4096, counts=None):
    if counts is None:
        yield HEADER
    written = missing = boundary = 0
    width = 2 * radius + 1
    for (read, tid), data in groups(src):
        info = annotation.get(tid.split(b'.')[0])
        if not info:
            missing += 1
            continue
        chrom, strand, packed = info
        n = len(packed) // 16
        exons = struct.unpack('<%dQ' % (n * 2), packed)
        starts, cumulative = exons[:n], exons[n:]
        if len(data) < width:
            continue
        positions = list(data)
        # Carry the window fringe between blocks. Do not recompute overlap.
        values = {}
        for begin in range(0, len(positions), batch_size):
            stop = min(len(positions), begin + batch_size)
            values.update(statistics(data, positions[begin:stop]))
            for i in range(max(radius, begin-radius), stop-radius):
                window = sorted(positions[i-radius:i+radius+1])
                if window[-1] - window[0] != width - 1:
                    continue
                p = positions[i]
                g = locate(p, strand, starts, cumulative)
                motif = fetch(chrom, g - 6, g + 7).upper()
                if len(motif) != 13:
                    boundary += 1
                    continue
                if strand == b'-':
                    motif = motif.translate(COMPLEMENT)[::-1]
                sequence = b''.join(data[k][0][:1] for k in window[:-1]) + data[window[-1]][0]
                columns = (b'|'.join(c) for c in zip(*(values[k] for k in window)))
                yield (b'\t'.join((chrom, str(g).encode(), motif, strand, tid,
                                    str(p).encode(), read, sequence, *columns)) + b'\n')
                written += 1
            keep = max(0, stop - 2 * radius)
            values = {k: values[k] for k in positions[keep:stop]}
            for k in positions[max(0, begin-2*radius):keep]:
                del data[k]
    if counts is not None:
        counts[:] = written, missing, boundary

def batches(src, target, annotation):
    """Only cut between complete consecutive read/transcript groups."""
    header = None
    chunk = bytearray()
    last = None
    subset = {}
    for line in src:
        if line.isspace() or line.startswith(b'#'):
            continue
        if line.startswith((b'contig\t', b'chrom\tcontig\t')):
            if header is None:
                header = line
                tx, rn = indices(fields(line), 'contig', 'read_index/read_name')
                limit = max(tx, rn) + 1
            elif fields(line) != fields(header):
                raise ValueError('Eventalign column order changed mid-file')
            continue
        if header is None:
            raise ValueError('Expected eventalign header before data')
        cols = line.split(b'\t', limit)
        key = cols[tx], cols[rn].rstrip(b'\r\n')
        if key != last:
            if len(chunk) >= target:
                yield bytes(chunk), subset
                chunk.clear()
                subset = {}
            tid = key[0].split(b'.')[0]
            if tid not in subset:
                subset[tid] = annotation.get(tid)
        if not chunk:
            chunk.extend(header)
        chunk.extend(line)
        last = key
    if header is None:
        raise ValueError('No eventalign header')
    yield (bytes(chunk) if chunk else header), subset

_STATE = None

def process_block(chunk, annotation):
    fetch, radius, batch_size = _STATE
    counts = [0, 0, 0]
    out = io.BytesIO()
    out.writelines(signal_rows(io.BytesIO(chunk), annotation, fetch, radius, batch_size, counts))
    return out.getvalue(), counts

def ordered(src, raw, workers, target, gp, chroms):
    if workers == 1:
        annotation = transcripts(gp, chroms)
        for chunk, subset in batches(src, target, annotation):
            yield process_block(chunk, subset), raw.tell() if raw else 0
        return
    pending = deque()
    # Older executors do not accept mp_context. On Linux the default can
    # already be fork. Never rely on spawn to inherit the FASTA reader.
    if mp.get_start_method() == 'fork':
        executor = ProcessPoolExecutor(max_workers=workers)
    else:
        try:
            executor = ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork'))
        except TypeError as exc:
            if 'mp_context' not in str(exc):
                raise
            print('No fork support in this executor. Using --threads 1.', file=sys.stderr)
            yield from ordered(src, raw, 1, target, gp, chroms)
            return
    with executor as pool:
        # Start fork workers before the large annotation dictionary is allocated.
        pool.submit(os.getpid).result()
        annotation = transcripts(gp, chroms)
        for chunk, subset in batches(src, target, annotation):
            pending.append((pool.submit(process_block, chunk, subset), raw.tell() if raw else 0))
            if len(pending) >= workers + 1:
                job, mark = pending.popleft()
                yield job.result(), mark
        while pending:
            job, mark = pending.popleft()
            yield job.result(), mark

def bar(value):
    filled = value * 30 // 100
    print('\r[' + '=' * filled + ' ' * (30 - filled) + '] %3d%%' % value,
          end='\n' if value == 100 else '', file=sys.stderr, flush=True)

def args_make(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('--input', required=True, metavar='FILE',
                        help='Eventalign TSV, optionally gzipped, or - for stdin')
    parser.add_argument('--output', required=True, metavar='FILE',
                        help='Signal features as TSV, .gz, or - for stdout')
    parser.add_argument('--fasta', required=True, metavar='FILE',
                        help='Reference genome FASTA')
    parser.add_argument('--genepred', required=True, metavar='FILE',
                        help='10-column GenePred annotation (not GTF)')
    parser.add_argument('--chroms', metavar='LIST',
                        help='Chromosomes to keep, e.g. chr1,chr2,chrX')
    parser.add_argument('--samples', type=positive, metavar='N',
                        help='Accepted but ignored. Statistics use all samples.')
    parser.add_argument('--radius', type=positive, default=2, metavar='N',
                        help='Positions on each side of the center (default 2)')
    parser.add_argument('--cache', type=positive, default=32, metavar='MiB',
                        help='Total FASTA cache across workers (default 32)')
    parser.add_argument('--batch', type=positive, default=1024, metavar='N',
                        help='Positions per statistics batch within a read (default 1024)')
    parser.add_argument('--tmpdir', metavar='DIR',
                        help='Temporary directory for compressed FASTA files')

    parallel = sys.platform.startswith('linux') and hasattr(os, 'pread')
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1
    parser.add_argument('--threads', type=positive, metavar='N',
                        default=min(2, cpus) if parallel else 1,
                        help='Worker processes (default up to 2 on Linux, otherwise 1)')
    parser.add_argument('--chunk', type=positive, default=192, metavar='KiB',
                        help='Target job size, rounded up to whole read groups (default 192)')
    parser.add_argument('--progress', type=int, choices=(0, 1), default=1,
                        help='Show progress on stderr (1 on, 0 off, default 1)')
    compression_arg(parser)
    args = parser.parse_args(argv)
    if not parallel and args.threads != 1:
        parser.error('Use --threads 1 outside Linux with pread')
    return args

def main():
    a = args_make()
    global _STATE
    chroms = {c.strip().encode() for c in a.chroms.split(',')} if a.chroms else None
    track = []
    done = 0
    try:
        with genome(a.fasta, a.cache, a.tmpdir, a.threads) as fetch, source(a.input, track) as src:
            _STATE = (fetch, a.radius, a.batch)
            raw = track[0] if track else None
            size = os.fstat(raw.fileno()).st_size if raw else 0
            live = a.progress and size and sys.stderr.isatty()
            if live:
                bar(0)
            written = missing = boundary = 0
            with output(a.output, a.level, a.input,
                        a.genepred, a.fasta, a.fasta + '.fai') as dest:
                dest.write(HEADER)
                for (result, counts), mark in ordered(
                        src, raw, a.threads, a.chunk * 1024, a.genepred, chroms):
                    dest.write(result)
                    written += counts[0]
                    missing += counts[1]
                    boundary += counts[2]
                    if live:
                        value = min(99, mark * 100 // size)
                        if value > done:
                            done = value
                            bar(done)
    finally:
        _STATE = None
    if a.progress:
        bar(100)
    if not written:
        print('Warning: no signal windows. Unmatched groups: %d, incomplete windows: %d'
              % (missing, boundary), file=sys.stderr)


if __name__ == '__main__':
    main()
