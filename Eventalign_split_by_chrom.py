#!/usr/bin/env python3
"""Annotate or split a gzip-compressed Nanopolish table using a GTF.

Python 3.7+, standard library only. Use --single-output to keep matching
rows in input order in one .gz file, plain TSV, or stdout (-). Alternatively,
--output_prefix makes one .gz per selected chromosome, even without matches.
Both modes prepend a chrom column. Existing output files are replaced on success.
Input transcript IDs are matched exactly, including any version suffix.
"""
import argparse
import gzip
import io
import os
import re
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
    opener = gzip.open if str(filename).endswith('.gz') else open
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
                 output_prefix=None, single_output=None):
    """Every real file is staged next to its target. Stdout is streamed."""
    if threads < 1 or buffer_kb < 1:
        raise ValueError('threads and buffer size must be positive integers.')
    if not 0 <= compresslevel <= 9:
        raise ValueError('compresslevel must be between 0 and 9.')
    if (output_prefix is None) == (single_output is None):
        raise ValueError('Choose either an output prefix or a single output.')
    single = single_output is not None
    pipe = single and str(single_output) == '-'
    if single:
        targets = {} if pipe else {None: Path(single_output)}
    else:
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
            streams = {None: sys.stdout.buffer} if pipe else {}
            for key, path in paths.items():
                if path.name.lower().endswith(('.gz', '.gzip')):
                    file = gzip.open(path, 'wb', compresslevel=compresslevel)
                else:
                    file = open(path, 'wb')
                streams[key] = stack.enter_context(file)
            if single:
                # One shared stream, buffer, and pending job for all chromosomes.
                shared = _Output(streams[None])
                outputs = dict.fromkeys(chroms, shared)
            else:
                outputs = {c: _Output(streams[c]) for c in chroms}

            # A single file can overlap one writer with the reader. Multiple
            # chromosome files can also compress independently in parallel.
            workers = min(threads, len(streams))
            pool = None
            if threads > 1 and not pipe:
                pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
            compressor = _Compressor(pool, 2 * workers)
            _route(src, mapping, outputs, compressor, buffer_kb * 1024,
                   write_header, binary_keys)
            if pipe:
                sys.stdout.buffer.flush()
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


def args_make(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input_signal_filename', '-i', required=True,
                        help='Gzip-compressed Nanopolish signal file')
    parser.add_argument('--gtf_file', '-g', required=True, help='Annotation .gtf or .gtf.gz')
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument('--output_prefix', '-o', help='Create <prefix>.<chrom>.gz files')
    target.add_argument('--single-output', '--single_output', metavar='FILE',
                        help='Write one .gz/.gzip, plain TSV, or plain text stdout (-)')
    parser.add_argument('--header', required=True, choices=['True', 'False'],
                        help='Prepend chrom to the input contig header, or omit that header')
    parser.add_argument('--chroms', default=','.join(DEFAULT_CHROMS),
                        help='Comma-separated names matching the GTF exactly')
    parser.add_argument('--compresslevel', type=int, choices=range(10), default=6,
                        help='Gzip level (default 6, use 1 for faster compression)')
    parser.add_argument('--threads', '-t', type=_positive, default=4,
                        help='Compression threads across chromosomes (default 4, 1 for serial)')
    parser.add_argument('--buffer-kb', '--buffer_kb', type=_positive, default=128,
                        help='Output buffer in KiB per chromosome (default 128)')
    return parser.parse_args(argv)


def main(argv=None):
    args = args_make(argv)
    chroms = _validate_chroms(c.strip() for c in args.chroms.split(',') if c.strip())
    mapping = annotation_fileread_from_gtf(args.gtf_file, chroms, binary_keys=True)
    _write_table(args.input_signal_filename, mapping, chroms, args.header == 'True',
                 args.compresslevel, args.threads, args.buffer_kb, True, args.gtf_file,
                 output_prefix=args.output_prefix, single_output=args.single_output)


if __name__ == '__main__':
    try:
        main()
    except (OSError, EOFError, ValueError) as exc:
        raise SystemExit(f'Error: {exc}')
