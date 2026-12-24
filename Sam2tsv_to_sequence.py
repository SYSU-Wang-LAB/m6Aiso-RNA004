"""Convert sam2tsv to one grouped alignment table in a single pass."""
import argparse
import gzip
import io
import sys
import tempfile
from contextlib import contextmanager, nullcontext
from pathlib import Path

HEADER = b'readname\ttranscript_id\tbaseread\tbaseref\trefposi\tquality\n'

@contextmanager
def source(path):
    """Read plain or gzip-compressed bytes without closing stdin."""
    stream = nullcontext(sys.stdin.buffer) if str(path) == '-' else open(path, 'rb')
    with stream as raw:
        if raw.peek(2)[:2] == b'\x1f\x8b':
            with gzip.GzipFile(fileobj=raw, mode='rb') as gz, io.BufferedReader(gz, 256 * 1024) as f:
                yield f
        else:
            yield raw

@contextmanager
def output(filename, level, *inputs):
    """Write to stdout or replace the destination only after a successful conversion."""
    if str(filename) == '-':
        yield sys.stdout.buffer
        return
    dest = Path(filename)
    if any(dest.resolve() == Path(p).resolve() for p in inputs if p and str(p) != '-'):
        raise ValueError('Output path must differ from all inputs')
    if dest.exists() and not dest.is_file():
        raise ValueError('Output must be a regular file or -')
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(dest.parent)) as tmp:
        staged = Path(tmp) / dest.name
        if dest.suffix.lower() in ('.gz', '.gzip'):
            with gzip.open(staged, 'wb', compresslevel=level) as gz, io.BufferedWriter(gz, 256 * 1024) as f:
                yield f
        else:
            with staged.open('wb', buffering=256 * 1024) as f:
                yield f
        staged.replace(dest)

def fields(line):
    return line.rstrip(b'\r\n').split(b'\t')

def indices(header, *choices):
    def locate(names):
        for name in names.split('/'):
            column = name.encode()
            if column in header:
                return header.index(column)
        raise ValueError('Missing TSV column: ' + names)

    return tuple(locate(names) for names in choices)

def allowed_transcripts(annotation, chroms):
    keep = set()
    with source(annotation) as f:
        for line in f:
            if line.startswith((b'#', b'trans_id\t')) or not line.strip():
                continue
            tid, chrom = line.rstrip(b'\r\n').split(b'\t', 2)[:2]
            if not chroms or chrom in chroms:
                keep.add(tid)
    if not keep:
        raise ValueError('Annotation contains no matching transcripts')
    return keep

def converted_rows(src, keep=None, compact=False):
    yield HEADER
    key = None
    columns = None
    previous_tid = None
    accept = False

    def flush():
        return (b'\t'.join((*key, b''.join(read), b''.join(ref),
                              b';'.join(pos), b''.join(qual))) + b'\n')

    for line in src:
        if line.startswith((b'#READ_NAME\t', b'#Read-Name\t')):
            columns = indices(fields(line), '#READ_NAME/#Read-Name', 'CHROM',
                              'BASE/READ-BASE', 'REF/REF-BASE', 'REF_POS/REF-POS1',
                              'QUAL/READ-QUAL')
            rn, tx, rb, rf, rp, qu = columns
            continue
        if line.startswith(b'#') or line.isspace():
            continue
        if columns is None:
            raise ValueError('Expected a sam2tsv header before alignment rows')
        row = fields(line)
        tid = row[tx]
        if previous_tid != tid:
            previous_tid = tid
            accept = keep is None or tid in keep
        new_key = (row[rn], tid)
        if key is not None and key != new_key:
            yield flush()
            key = None
        if not accept:
            continue
        if key is None:
            key = new_key
            read, ref, pos, qual = [], [], [], []
        read.append(row[rb])
        pos.append(row[rp])
        if not compact:
            ref.append(row[rf])
            qual.append(row[qu])
    if columns is None:
        raise ValueError('No sam2tsv header found')
    if key is not None:
        yield flush()

def convert(src, dest, keep=None):
    count = 0
    for count, line in enumerate(converted_rows(src, keep)):
        dest.write(line)
    return count

def args_make(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument('--input', required=True, help='sam2tsv table (plain, gzip or - for stdin)')
    p.add_argument('--output', required=True, help='Grouped TSV (.gz or .gzip for gzip, - for stdout)')
    p.add_argument('--chroms', help='Comma-separated chromosomes, e.g. chr1,chr2')
    p.add_argument('--annotation', help='Table with transcript ID and chromosome in the first two columns')
    p.add_argument('--level', type=int, choices=range(10), default=1,
                   help='Gzip compression level (default 1)')

    args = p.parse_args(argv)
    if args.chroms and not args.annotation:
        p.error('--chroms requires --annotation')
    if args.input == args.annotation == '-':
        p.error('Only one of --input and --annotation can read stdin')
    return args

def main():
    a = args_make()
    chroms = {c.strip().encode() for c in a.chroms.split(',')} if a.chroms else None
    keep = allowed_transcripts(a.annotation, chroms) if a.annotation else None
    with source(a.input) as src, output(a.output, a.level, a.input, a.annotation) as dest:
        count = convert(src, dest, keep)
    print('Alignment groups:', count, file=sys.stderr)

if __name__ == '__main__':
    main()
