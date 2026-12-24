#!/usr/bin/env python3
import argparse
import gzip
import importlib
import importlib.util
import importlib.machinery
import inspect
import io
import os
from pathlib import Path
import sys
import tempfile
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager


def positive(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError('Expected a positive integer')
    return number

def boolean(value):
    if value.lower() in ('true', 'yes', '1'):
        return True
    if value.lower() in ('false', 'no', '0'):
        return False
    raise argparse.ArgumentTypeError('Use True or False')

def model_files(value, multi=None):
    path = Path(value).expanduser()
    if path.is_dir():
        paths = sorted((f for f in path.iterdir()
                        if f.is_file() and not f.name.startswith('.') and f.suffix.lower() == '.pt'),
                       key=lambda f: f.name)
    elif not path.is_file():
        raise ValueError('Model file or directory does not exist: ' + str(path))
    elif path.suffix.lower() in ('.pt', '.pth') or multi is False:
        if multi is False and path.suffix.lower() in ('.txt', '.tsv'):
            raise ValueError('For a model list use --multi True or omit --multi')
        paths = [path]
    else:
        paths = []
        with path.open('r', encoding='utf-8-sig') as lines:
            for number, line in enumerate(lines, 1):
                name = line.strip()
                if not name or name.startswith('#'):
                    continue
                if '\t' in name:
                    raise ValueError('Expected one model path per line at line %d' % number)
                entry = Path(name).expanduser()
                # Legacy lists resolve relative paths from the working directory.
                if not entry.is_absolute() and not entry.is_file():
                    entry = path.parent / entry
                paths.append(entry)
    if not paths:
        raise ValueError('No models found in ' + str(path))
    if multi is False and len(paths) != 1:
        raise ValueError('--multi False requires exactly one model')
    for entry in paths:
        if not entry.is_file():
            raise ValueError('Model file not found: ' + str(entry))
    return paths


FEATURES = (b'mean', b'stdv', b'length', b'skew', b'kurtosis', b'min',
            b'quantile_25', b'median', b'quantile_75', b'max')

def base_table(np):
    codes = np.full((256, 5), np.nan, dtype=np.float32)
    for i, base in enumerate(b'ATCG.'):
        codes[base] = 0
        codes[base, i] = 1
    codes[ord('N')] = codes[ord('*')] = 0.25
    return codes

def arrays(names, sequences, signals, codes, np):
    n = len(names)
    bases = np.frombuffer(b''.join(sequences), dtype=np.uint8).reshape(n, 2, 7)
    encoded = codes[bases]
    if np.isnan(encoded).any():
        i, j, k = np.argwhere(np.isnan(encoded[..., 0]))[0]
        raise ValueError('Unknown base %r at %r' % (chr(int(bases[i,j,k])), names[i]))
    seq = encoded.transpose(0, 2, 1, 3).reshape(n, 7, 10)
    # Match original float -> torch.float32 conversion. A final guard value
    # catches old NumPy versions which silently stop at malformed text.
    buf = b'|'.join(signals) + b'|0'
    values = np.fromstring(buf, dtype=np.float64, sep='|')
    if values.size != n * 50 + 1 or values[-1] != 0:
        raise ValueError('Malformed numeric data in block starting at %r' % names[0])
    signal = values[:-1].reshape(n, 10, 5)[:, :, 1:4].transpose(0, 2, 1)
    return names, seq, np.ascontiguousarray(signal, dtype=np.float32)

def feature_batches(src, size, np):
    codes = base_table(np)
    names, sequences, signals = [], [], []
    cols = None
    for number, line in enumerate(src, 1):
        if line.isspace():
            continue
        row = line.rstrip(b'\r\n').split(b'\t')
        if row[0] == b'chrom':
            cols = {name: i for i, name in enumerate(row)}
            if b'base_calling_sequence' in cols:
                cols.setdefault(b'base_calling_sequecne', cols[b'base_calling_sequence'])
            labels = (b'chrom', b'genome_position', b'strand', b'readname',
                      b'genome_motif', b'base_calling_sequecne')
            try:
                c, g, s, r, m, b = (cols[key] for key in labels)
                order = [cols[key] for key in FEATURES]
            except KeyError as exc:
                raise ValueError('Missing input column: %s' % exc.args[0].decode()) from exc
            highest = max(order + [c, g, s, r, m, b])
            continue
        if cols is None:
            raise ValueError('Expected the feature table header beginning with chrom')
        if len(row) <= highest or len(row[m]) != 13 or len(row[b]) != 13:
            raise ValueError('Incomplete row or wrong 13-base windows at line %d' % number)
        features = [row[i] for i in order]
        if any(x.count(b'|') != 4 for x in features):
            raise ValueError('Expected five positions per feature at line %d' % number)
        # Keep rows independent even if site IDs repeat.
        names.append(b';'.join((row[c], row[g], row[s], row[r], row[m][2:11])))
        sequences.append(row[m][3:10] + row[b][3:10])
        signals.append(b'|'.join(features))
        if len(names) == size:
            block = arrays(names, sequences, signals, codes, np)
            names, sequences, signals = [], [], []
            yield block
            del block
    if cols is None:
        raise ValueError('No feature table header')
    if names:
        yield arrays(names, sequences, signals, codes, np)

def prefetch(blocks, enabled):
    if not enabled:
        yield from blocks
        return
    # Only the reader thread touches the generator. At most one block ahead.
    with ThreadPoolExecutor(max_workers=1) as pool:
        pending = pool.submit(next, blocks, None)
        while True:
            block = pending.result()
            if block is None:
                return
            pending = pool.submit(next, blocks, None)
            yield block
            del block

@contextmanager
def feature_file(path):
    with open(path, 'rb') as raw:
        if raw.peek(2)[:2] == b'\x1f\x8b':
            with gzip.GzipFile(fileobj=raw) as gz, io.BufferedReader(gz, 256 * 1024) as f:
                yield f
        else:
            yield raw

@contextmanager
def result_file(path):
    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(dest.parent)) as tmp:
        staged = Path(tmp) / dest.name
        if dest.suffix.lower() in ('.gz', '.gzip'):
            handle = gzip.open(str(staged), 'wb', compresslevel=1)
        else:
            handle = open(staged, 'wb', buffering=512 * 1024)
        with handle:
            yield handle
        os.replace(str(staged), str(dest))

def configure_model_code(paths, explicit=None):
    """Bind the training package even when the driver lives elsewhere."""
    if explicit:
        base = Path(explicit).expanduser().absolute()
        if base.name == 'ResNet.py':
            base = base.parent
        candidates = [base, base / 'models']
    else:
        roots = [Path(__file__).absolute().parent, Path(__file__).resolve().parent]
        for pt in paths:
            for folder in (pt.absolute().parent, pt.resolve().parent):
                roots.extend((folder.parent, folder))
        candidates = [r / 'models' for r in dict.fromkeys(roots)]
    matches = {}
    for folder in candidates:
        source = folder / 'ResNet.py'
        if source.is_file():
            matches.setdefault(source.resolve(), folder)
    if len(matches) > 1:
        raise ValueError('Multiple ResNet.py files. Select one with --code: '
                         + ', '.join(map(str, matches.values())))
    if not matches:
        if explicit or 'models.ResNet.' in class_hints(paths[0]):
            raise ValueError('Cannot find ResNet.py. Checked: %s. Set --code '
                             'to the directory containing the original ResNet.py and '
                             'ResNet_blocks.py.' % ', '.join(str(d / 'ResNet.py')
                                                            for d in candidates))
        return  # Other checkpoints may use installed modules.
    folder = next(iter(matches.values()))
    source = folder / 'ResNet.py'
    print('Model source: %s' % source, file=sys.stderr)
    # Support both "from models..." and old "from ResNet_blocks..." imports.
    sys.path[:0] = [str(folder.parent), str(folder)]
    importlib.invalidate_caches()
    pkg = sys.modules.get('models')
    if pkg is not None:
        locations = [Path(p).resolve() for p in getattr(pkg, '__path__', ())]
        if folder.resolve() not in locations:
            raise RuntimeError('A different models package is already loaded: %s. '
                               'Expected %s. Run in a clean Python process.' %
                               (getattr(pkg, '__file__', locations), folder))
    try:
        if pkg is None:
            init = folder / '__init__.py'
            if init.is_file():
                spec = importlib.util.spec_from_file_location(
                    'models', str(init), submodule_search_locations=[str(folder)])
            else:
                # An explicit namespace package avoids shadowing by installed packages.
                spec = importlib.machinery.ModuleSpec('models', None, is_package=True)
                spec.submodule_search_locations = [str(folder)]
            pkg = importlib.util.module_from_spec(spec)
            sys.modules['models'] = pkg
            if init.is_file():
                spec.loader.exec_module(pkg)
        module = importlib.import_module('models.ResNet')
    except Exception as exc:
        raise RuntimeError('Cannot import models.ResNet from %s (%s: %s). '
                           'Check ResNet_blocks.py and the training dependencies. '
                           'Use --debug for the full traceback.' %
                           (source, type(exc).__name__, exc)) from exc
    if Path(module.__file__).resolve() != source.resolve():
        raise RuntimeError('Imported %s instead of %s' % (module.__file__, source))

def class_hints(path):
    """Read GLOBAL names in common PyTorch zip files without executing pickle."""
    import pickletools
    import zipfile
    hints = []
    try:
        with zipfile.ZipFile(str(path)) as archive:
            for entry in archive.infolist():
                if entry.filename.split('/')[-1] != 'data.pkl' or entry.file_size > 8388608:
                    continue
                for op, value, _ in pickletools.genops(archive.read(entry)):
                    if op.name == 'GLOBAL' and value.startswith(('models.', 'models ')):
                        hints.append(value.replace(' ', '.'))
    except (OSError, zipfile.BadZipFile, ValueError, EOFError, RuntimeError):
        pass
    return ', '.join(dict.fromkeys(hints))

def import_failure(path, exc):
    hints = class_hints(path)
    detail = ' Checkpoint references: %s.' % hints if hints else ''
    message = 'Cannot load %s: %s.%s' % (path, exc, detail)
    if getattr(exc, 'name', '') in ('models', 'models.ResNet', 'models.ResNet_blocks',
                                      'ResNet_blocks', 'ResNet'):
        message += ' Use --code /path/to/Script/models with the original model code.'
    elif isinstance(exc, AttributeError):
        message += ' Check that the Python classes match the checkpoint version.'
    else:
        message += ' Check dependencies in the training environment.'
    return message + ' Use --debug for the full traceback.'

def load_model(path, device, torch):
    # Only unpickle whole modules from trusted sources.
    kwargs = {'map_location': 'cpu'}
    if 'weights_only' in inspect.signature(torch.load).parameters:
        kwargs['weights_only'] = False
    try:
        model = torch.load(str(path), **kwargs)
    except (ImportError, AttributeError) as exc:
        raise RuntimeError(import_failure(path, exc)) from exc
    if not isinstance(model, torch.nn.Module):
        raise ValueError('Expected a saved PyTorch module in %s. A state_dict alone '
                         'requires the original model definition.' % path)
    return model.to(device).eval()

def format_rows(names, widths, kind, raw):
    # %r on Python floats preserves the original str(float) precision.
    import struct
    fmt = b'\t' + b'\t'.join(b','.join([b'%r'] * k) for k in widths) + b'\n'
    unpack = struct.Struct('=' + str(sum(widths)) + kind)
    if len(raw) != len(names) * unpack.size:
        raise ValueError('Prediction row count or size mismatch')
    return b''.join(name + fmt % row for name, row in zip(names, unpack.iter_unpack(raw)))

def format_worker(pipe):
    # Spawned workers only import the standard library. No CUDA context or models.
    try:
        while True:
            task = pipe.recv()
            if task is None:
                return
            pipe.send_bytes(format_rows(*task))
            del task
    except EOFError:
        return
    finally:
        pipe.close()

class OrderedOutput:
    """One outstanding batch per process, written strictly in submission order."""
    def __init__(self, dest, count):
        self.dest = dest
        self.count = count
        self.workers = []
        self.pending = deque()
        self.wait = 0.0

    def __enter__(self):
        if self.count:
            import multiprocessing
            ctx = multiprocessing.get_context('spawn')
            try:
                for _ in range(self.count):
                    parent, child = ctx.Pipe()
                    proc = ctx.Process(target=format_worker, args=(child,), daemon=True)
                    proc.start()
                    child.close()
                    self.workers.append((parent, proc))
            except BaseException:
                self.close(True)
                raise
        return self

    def receive(self):
        pipe = self.pending.popleft()
        try:
            self.dest.write(pipe.recv_bytes())
        except (EOFError, BrokenPipeError) as exc:
            raise RuntimeError('Formatter stopped unexpectedly. Retry with --writers 0.') from exc
        return pipe

    def submit(self, names, widths, result):
        t = time.monotonic()
        arr = result.numpy() if hasattr(result, 'numpy') else result
        kind = arr.dtype.char
        if kind not in ('f', 'd', 'e', 'b', 'B', 'h', 'H', 'i', 'I', 'q', 'Q', '?'):
            # Handle NumPy long on platforms where its size is not fixed.
            if kind in ('l', 'L'):
                kind = ('q' if arr.itemsize == 8 else 'i') if kind == 'l' else ('Q' if arr.itemsize == 8 else 'I')
            else:
                raise ValueError('Unsupported prediction dtype: %s' % arr.dtype)
        task = (names, widths, kind, arr.tobytes())
        if not self.count:
            self.dest.write(format_rows(*task))
        else:
            if len(self.pending) < self.count:
                pipe = self.workers[len(self.pending)][0]
            else:
                pipe = self.receive()
            pipe.send(task)
            self.pending.append(pipe)
        self.wait += time.monotonic() - t

    def close(self, failed):
        for pipe, proc in self.workers:
            if failed and proc.is_alive():
                proc.terminate()
            pipe.close()
            proc.join()
        if not failed and any(p.exitcode != 0 for _, p in self.workers):
            raise RuntimeError('A formatter process failed')

    def __exit__(self, typ, value, tb):
        failed = True
        try:
            if typ is None:
                t = time.monotonic()
                while self.pending:
                    self.receive()
                for pipe, _ in self.workers:
                    pipe.send(None)
                self.wait += time.monotonic() - t
                failed = False
        finally:
            self.close(failed)


class Ensemble:
    def __init__(self, models, torch, graph_size):
        self.models = models
        self.torch = torch
        self.graph_size = graph_size
        self.graph = None

    def forward(self, xs, ys):
        torch = self.torch
        n = xs.shape[0]
        outputs, widths = [], []
        for i, model in enumerate(self.models):
            labels = model(sequence_batch=xs, signal_batch=ys)
            if not torch.is_tensor(labels) or labels.ndim not in (1, 2) or labels.shape[0] != n:
                raise ValueError('Model %d must return [N] or [N,C]' % (i+1))
            labels = labels.reshape(n, -1)
            outputs.append(labels)
            widths.append(labels.shape[1])
        joined = outputs[0] if len(outputs) == 1 else torch.cat(outputs, dim=1)
        return joined, widths

    def __call__(self, xs, ys):
        # Only replay full-size batches. Never pad the final batch.
        if xs.shape[0] != self.graph_size:
            return self.forward(xs, ys)
        cuda = self.torch.cuda
        if self.graph is None:
            self.x, self.y = xs.clone(), ys.clone()
            stream = cuda.Stream()
            stream.wait_stream(cuda.current_stream())
            with cuda.stream(stream):
                for _ in range(3):
                    self.forward(self.x, self.y)
            cuda.current_stream().wait_stream(stream)
            self.graph = cuda.CUDAGraph()
            try:
                with cuda.graph(self.graph, stream=stream):
                    self.result = self.forward(self.x, self.y)
            except Exception as exc:
                raise RuntimeError('CUDA capture failed. Retry without --graphs. %s' % exc) from exc
        else:
            self.x.copy_(xs)
            self.y.copy_(ys)
        self.graph.replay()
        return self.result

def predict_block(names, seq, signal, ensemble, batch_size, device, writer, torch):
    x, y = torch.from_numpy(seq), torch.from_numpy(signal)
    if device.type == 'cuda':
        # One upload per feature tensor per chunk. All models reuse the same slices.
        x = x.pin_memory().to(device, non_blocking=True)
        y = y.pin_memory().to(device, non_blocking=True)
    packed = None
    for begin in range(0, len(names), batch_size):
        end = min(begin + batch_size, len(names))
        joined, widths = ensemble(x[begin:end].transpose(2, 1), y[begin:end].transpose(2, 1))
        if device.type == 'cuda' and len(names) > batch_size:
            # Graph replay overwrites its output. Save each batch before the next
            # replay, and synchronize only once for the whole chunk.
            if packed is None:
                packed = joined.new_empty((len(names), joined.shape[1]))
                layout = widths
            if widths != layout or joined.dtype != packed.dtype:
                raise ValueError('Model output layout changed between batches')
            packed[begin:end].copy_(joined)
        else:
            submit_result(writer, names[begin:end], widths, joined)
        del joined
    if packed is not None:
        submit_result(writer, names, layout, packed)

def submit_result(writer, names, widths, tensor):
    result = tensor.cpu()
    if str(result.dtype) == 'torch.bfloat16':
        result = result.float()
    # Limit IPC and temporary bytes objects even when the GPU batch is very big.
    for start in range(0, len(names), 1024):
        writer.submit(names[start:start + 1024], widths, result[start:start + 1024])

def bar(value):
    filled = value * 30 // 100
    print('\r[' + '=' * filled + ' ' * (30-filled) + '] %3d%%' % value,
          file=sys.stderr, end='\n' if value == 100 else '', flush=True)

def run(a, paths):
    try:
        import numpy as np
        import torch
    except ImportError as exc:
        raise RuntimeError('Use the original NumPy and PyTorch environment. %s' % exc) from exc
    if a.check or a.debug:
        print('Python: %s\nScript: %s' % (sys.executable, Path(__file__).resolve()),
              file=sys.stderr)
        hints = class_hints(paths[0])
        if hints:
            print('%s references: %s' % (paths[0].name, hints), file=sys.stderr)
    configure_model_code(paths, a.code)
    if a.check:
        for path in paths:
            model = load_model(path, torch.device('cpu'), torch)
            print('%s  %s.%s' % (path.name, type(model).__module__, type(model).__name__))
            del model
        print('OK: loaded %d models on CPU. No prediction file created.' % len(paths))
        return
    auto = 'cuda' if torch.cuda.is_available() else 'cpu'
    device = torch.device(auto if a.device == 'auto' else a.device)
    if device.type == 'cuda':
        if not torch.cuda.is_available():
            raise ValueError('CUDA is unavailable. Select --device cpu or check your GPU environment.')
        if device.index is not None:
            torch.cuda.set_device(device.index)
    if a.graphs and (device.type != 'cuda' or not hasattr(torch.cuda, 'CUDAGraph')
                          or not hasattr(torch.cuda, 'graph')):
        raise ValueError('--graphs requires CUDA and compatible PyTorch. Omit this flag.')
    if a.graphs and a.chunk < a.batch:
        raise ValueError('Use --chunk >= --batch with --graphs')
    models = [load_model(f, device, torch) for f in paths]
    inference = getattr(torch, 'inference_mode', torch.no_grad)
    ensemble = Ensemble(models, torch, a.batch if a.graphs else 0)
    workers = a.writers if a.writers is not None else int(device.type == 'cuda')
    started = time.monotonic()
    read_wait = 0.0
    total = os.path.getsize(a.input)
    live = a.progress and total and sys.stderr.isatty()
    rows = last = 0
    if live:
        bar(0)
    with feature_file(a.input) as src, result_file(a.output) as dest, inference(), OrderedOutput(dest, workers) as writer:
        # Record the byte count in the reader thread, before prefetching.
        def blocks():
            for names, x, y in feature_batches(src, a.chunk, np):
                yield names, x, y, raw.tell() if live else 0
        raw = src.raw.fileobj if isinstance(src.raw, gzip.GzipFile) else src
        stream = prefetch(blocks(), a.prefetch)
        try:
            ready = time.monotonic()
            for names, x, y, pos in stream:
                read_wait += time.monotonic() - ready
                predict_block(names, x, y, ensemble, a.batch, device, writer, torch)
                rows += len(names)
                if live:
                    value = min(99, pos * 100 // total)
                    if value > last:
                        bar(value)
                        last = value
                ready = time.monotonic()
        finally:
            stream.close()
    if a.progress:
        bar(100)
    if a.stats:
        elapsed = time.monotonic() - started
        print('rows=%d elapsed=%.3fs rows/s=%.1f input_wait=%.3fs output_stage=%.3fs writers=%d'
              % (rows, elapsed, rows/max(elapsed, 1e-9), read_wait, writer.wait, workers),
              file=sys.stderr)
    if not rows:
        print('Warning: input contained no prediction rows.', file=sys.stderr)

def args_make(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument('--model', required=True, metavar='PATH',
                   help='Trusted model file, directory of .pt files, or list of model paths')
    p.add_argument('--input', metavar='FILE', help='Feature table (TSV or gzip)')
    p.add_argument('--output', metavar='FILE', help='Predictions (TSV or gzip)')
    p.add_argument('--multi', type=boolean, default=None, metavar='BOOL',
                   help='Allow multiple models: True or False (auto if omitted)')
    p.add_argument('--expect', type=positive, metavar='N',
                   help='Require exactly N models')
    p.add_argument('--code', metavar='DIR',
                   help='Trusted directory containing ResNet.py or models/ResNet.py')

    modes = p.add_mutually_exclusive_group()
    modes.add_argument('--check', action='store_true',
                       help='Test model loading on CPU and exit without prediction')
    modes.add_argument('--list', action='store_true',
                       help='Show prediction column order without loading models')

    p.add_argument('--batch', type=positive, default=256, metavar='N',
                   help='Rows per prediction batch (default 256)')
    p.add_argument('--chunk', type=positive, default=8192, metavar='N',
                   help='Rows per input block (default 8192)')
    p.add_argument('--prefetch', type=int, choices=(0, 1), default=1,
                   help='Read one block ahead (default 1)')
    p.add_argument('--device', default='auto', help='auto, cuda:0 or cpu')
    p.add_argument('--progress', type=int, choices=(0, 1), default=1,
                   help='Show progress on stderr (default 1)')
    p.add_argument('--writers', type=int, choices=range(5),
                   help='Output formatting processes (default 1 on CUDA, 0 on CPU)')
    p.add_argument('--graphs', action='store_true',
                   help='Enable CUDA graph replay for compatible fixed-shape models')
    p.add_argument('--stats', action='store_true', help='Report throughput after model loading')
    p.add_argument('--debug', action='store_true', help='Show full exceptions')

    a = p.parse_args(argv)
    a.paths = model_files(a.model, a.multi)
    if a.expect is not None and len(a.paths) != a.expect:
        p.error('Expected %d models, found %d' % (a.expect, len(a.paths)))
    if a.list or a.check:
        return a
    if not a.input or not a.output:
        p.error('Specify --input and --output')
    if not Path(a.input).is_file():
        p.error('Input file not found: ' + a.input)
    dest = Path(a.output).resolve()
    if dest in [path.resolve() for path in a.paths + [Path(a.input), Path(a.model)]]:
        p.error('Output would overwrite an input')
    if dest.exists() and dest.suffix.lower() in ('.py', '.pyc', '.pt', '.pth'):
        p.error('Refusing to overwrite Python code or model files')
    if dest.is_dir():
        p.error('Output must be a file')
    return a


def main(argv=None):
    a = args_make(argv)
    if a.list:
        print('1\tsite_id')
        for i, path in enumerate(a.paths, 2):
            print('%d\t%s' % (i, path))
        return
    return run(a, a.paths)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, RuntimeError, OSError, EOFError) as exc:
        if '--debug' in sys.argv:
            raise
        raise SystemExit('\nError: %s' % exc)

