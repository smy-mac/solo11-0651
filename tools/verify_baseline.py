"""Offline correctness, crash recovery and process-level performance baseline."""
import argparse
from contextlib import contextmanager, redirect_stderr, redirect_stdout
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import random
import select
import signal
import socket
import statistics
import subprocess
import sys
import tempfile
import time
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(1, str(ROOT / 'tests'))

from oracle import connected, interpret, relabel
import stereo_molecule_wire as smw
from stereo_molecule_wire.__main__ import main as cli

PYTHON = sys.executable or '/proc/self/exe'
SEED = 43127
COMMAND = ['python3', '-B', 'tools/verify_baseline.py']


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def dump(value):
    return json.dumps(value, separators=(',', ':'), sort_keys=True).encode('ascii')


def part_rows(graph):
    return graph.atoms, graph.bonds, graph.stereo


def fixtures():
    rng = random.Random(SEED)
    packs = []
    for _ in range(16):
        ids = iter(rng.sample(range(128, 2**31), 448))
        atoms, bonds, marks = [], [], []
        anchor = None
        for _ in range(32):
            ring = [next(ids) for _ in range(3)]
            center, h, f, cl, br = (next(ids) for _ in range(5))
            a, b, ha, fa, hb, fb = (next(ids) for _ in range(6))
            if anchor is None:
                anchor = center
            for i, z, tetra in [*((i, 6, 0) for i in ring), (center, 6, rng.randint(1, 2)),
                                (h, 1, 0), (f, 9, 0), (cl, 17, 0), (br, 35, 0),
                                (a, 6, 0), (b, 6, 0), (ha, 1, 0), (fa, 9, 0), (hb, 1, 0), (fb, 9, 0)]:
                atoms.append((i, z, rng.choice((0, rng.randint(z, 3*z))), 0, tetra))
            bonds.extend([(ring[0], ring[1], 1), (ring[1], ring[2], 1), (ring[2], ring[0], 1),
                          *((center, i, 1) for i in (h, f, cl, br)),
                          (a, b, 2), (a, ha, 1), (a, fa, 1), (b, hb, 1), (b, fb, 1)])
            marks.append((a, b, rng.randint(1, 2)))
        atoms.sort()
        bonds = sorted((*sorted((a, b)), order) for a, b, order in bonds)
        marks = sorted((*sorted((a, b)), code) for a, b, code in marks)
        mapping = dict(zip((i for i, *_ in atoms), rng.sample(range(128, 2**31), len(atoms))))
        require((len(atoms), len(bonds), len(marks)) == (448, 384, 32), 'fixture scale')
        packs.append(((tuple(atoms), tuple(bonds), tuple(marks)), mapping, anchor))
    return packs


def prepare(directory, packs):
    for index, (rows, mapping, anchor) in enumerate(packs):
        pack = directory / str(index)
        pack.mkdir()
        (pack / 'input.json').write_bytes(dump(dict(zip(('atoms', 'bonds', 'stereo'), rows))))
        (pack / 'map.json').write_bytes(dump(sorted(mapping.items())))
        (pack / 'anchor').write_text(str(anchor), encoding='ascii')


def invoke(*args, checkpoint=None):
    code = cli([os.fspath(arg) for arg in args], checkpoint=checkpoint)
    require(code == 0, f'CLI exit {code} for {args}')


def operate(pack):
    initial, transformed = pack / 'first.smw', pack / 'renumbered.smw'
    invoke('encode', pack / 'input.json', '-o', initial)
    invoke('decode', initial, '-o', pack / 'first.json')
    invoke('renumber', initial, pack / 'map.json', '-o', transformed)
    invoke('decode', transformed, '-o', pack / 'renumbered.json')
    output = io.StringIO()
    with redirect_stdout(output):
        invoke('equivalent', initial, transformed, '--map', pack / 'map.json')
    require(output.getvalue() == 'true\n', 'mapped CLI equivalence')
    invoke('component', transformed, str(_mapped_anchor(pack)), '-o', pack / 'component.smw')


def _mapped_anchor(pack):
    # These files contain trusted, generated inputs. The command itself validates the map.
    return dict(json.loads((pack / 'map.json').read_bytes()))[int((pack / 'anchor').read_text())]


def check_outputs(directory, packs):
    for index, (rows, mapping, anchor) in enumerate(packs):
        pack = directory / str(index)
        transformed = relabel(*rows, mapping)
        for name, expected in [('first', rows), ('renumbered', transformed),
                               ('component', connected(*transformed, mapping[anchor]))]:
            require(interpret((pack / (name+'.smw')).read_bytes()) == expected, f'oracle mismatch {name}')
            if name != 'component':
                decoded = json.loads((pack / (name+'.json')).read_bytes())
                require(decoded == json.loads(dump(dict(zip(('atoms', 'bonds', 'stereo'), expected)))),
                        f'JSON mismatch {name}')


def remaining(deadline):
    delay = deadline-time.monotonic()
    if delay <= 0:
        raise TimeoutError('deadline exceeded')
    return delay


def read_signal(fd, length, deadline):
    if not select.select([fd], [], [], remaining(deadline))[0]:
        raise TimeoutError('barrier timeout')
    data = os.read(fd, length)
    require(bool(data), 'worker closed barrier before signaling')
    return data


class Children:
    def __init__(self, directory, evidence):
        self.directory = directory
        self.pending = {}
        self.evidence = evidence

    def spawn(self, name, action):
        stdout = self.directory / (name+'.stdout')
        stderr = self.directory / (name+'.stderr')
        sys.stdout.flush()
        sys.stderr.flush()
        pid = os.fork()
        if pid == 0:
            status = 1
            with stdout.open('w', encoding='utf-8') as out, stderr.open('w', encoding='utf-8') as err:
                with redirect_stdout(out), redirect_stderr(err):
                    try:
                        action()
                        status = 0
                    except BaseException:
                        traceback.print_exc()
            os._exit(status)
        self.pending[pid] = (name, stdout, stderr)
        return pid

    def _collect(self, pid, options):
        reaped, status, usage = os.wait4(pid, options)
        if not reaped:
            return None
        name, out, err = self.pending.pop(pid)
        result = dict(name=name, pid=pid, exit_status=os.waitstatus_to_exitcode(status),
                      ru_maxrss=usage.ru_maxrss, stdout=out.read_text(errors='replace') if out.exists() else '',
                      stderr=err.read_text(errors='replace') if err.exists() else '')
        self.evidence.append(result)
        return result

    def wait(self, pid, deadline):
        while (result := self._collect(pid, os.WNOHANG)) is None:
            time.sleep(min(0.01, remaining(deadline)))
        return result

    def close(self):
        for pid in self.pending:
            os.kill(pid, signal.SIGKILL)
        deadline = time.monotonic()+3
        for pid in list(self.pending):
            self.wait(pid, deadline)


@contextmanager
def children(directory, evidence):
    manager = Children(directory, evidence)
    try:
        yield manager
    finally:
        manager.close()


@contextmanager
def pipe():
    read, write = os.pipe()
    try:
        yield read, write
    finally:
        os.close(read)
        os.close(write)


def workload_round(directory, packs, evidence, deadline):
    deadline = min(deadline, time.monotonic()+90)
    directory.mkdir()
    prepare(directory, packs)
    timing = []
    with children(directory, evidence) as workers, pipe() as (go_r, go_w), pipe() as (ready_r, ready_w):
        def worker(index):
            os.close(go_w)
            os.close(ready_r)
            os.write(ready_w, b'R')
            os.close(ready_w)
            require(read_signal(go_r, 1, deadline) == b'G', 'invalid start signal')
            os.close(go_r)
            started = time.monotonic()
            for pack in range(index*8, (index+1)*8):
                operate(directory / str(pack))
            ended = time.monotonic()
            print(json.dumps([started, ended]))

        pids = [workers.spawn(f'worker-{i}', lambda i=i: worker(i)) for i in range(2)]
        require(read_signal(ready_r, 1, deadline) == b'R', 'first worker ready')
        require(read_signal(ready_r, 1, deadline) == b'R', 'second worker ready')
        release = time.monotonic()
        os.write(go_w, b'GG')
        results = [workers.wait(pid, deadline) for pid in pids]
        for result in results:
            require(result['exit_status'] == 0, f'worker failed: {result}')
            timing.append(json.loads(result['stdout']))
    overlap = min(end for _, end in timing)-max(start for start, _ in timing)
    require(overlap > 0, 'worker intervals did not overlap')
    elapsed = max(end for _, end in timing)-release
    check_outputs(directory, packs)
    remaining(deadline)
    return dict(seconds=elapsed, overlap_seconds=overlap, release=release, intervals=timing,
                throughput=16/elapsed, pids=pids, raw_rss=[result['ru_maxrss'] for result in results])


def recovery(directory, packs, evidence, deadline):
    directory.mkdir()
    prepare(directory, packs[:1])
    pack = directory / '0'
    target = pack / 'first.smw'
    previous = io.BytesIO()
    smw.encode(smw.Graph(), previous)
    target.write_bytes(previous.getvalue())
    deadline = min(deadline, time.monotonic()+20)
    args = ('encode', pack / 'input.json', '-o', target)
    with children(directory, evidence) as workers, pipe() as (ready_r, ready_w), pipe() as (hold_r, hold_w):
        def crash_writer():
            os.close(ready_r)
            os.close(hold_w)

            def checkpoint():
                os.write(ready_w, b'R')
                require(read_signal(hold_r, 1, deadline) == b'G', 'invalid recovery signal')

            invoke(*args, checkpoint=checkpoint)

        victim = workers.spawn('crash-writer', crash_writer)
        require(read_signal(ready_r, 1, deadline) == b'R', 'writer did not reach write phase')
        stale = list(pack.glob('.smw1-*.stage'))
        require(len(stale) == 1 and stale[0].stat().st_size == 16, 'first header write not staged')
        contender = run_command('contender', [PYTHON, '-B', '-m', 'stereo_molecule_wire', *args],
                                evidence, remaining(deadline))
        require(contender.returncode == 1 and b'output_busy' in contender.stderr, 'contention not rejected')
        os.kill(victim, signal.SIGKILL)
        require(workers.wait(victim, deadline)['exit_status'] == -signal.SIGKILL, 'writer not SIGKILLed')
        require(target.read_bytes() == previous.getvalue() and stale[0].exists(), 'old target not preserved')
        for name, command in [('restart-encode', args), ('restart-decode', ('decode', target, '-o', pack/'first.json'))]:
            result = run_command(name, [PYTHON, '-B', '-m', 'stereo_molecule_wire', *command],
                                 evidence, remaining(deadline))
            require(result.returncode == 0, f'{name} failed')
        require(not stale[0].exists(), 'abandoned staging file not cleared')
        rows = packs[0][0]
        require(interpret(target.read_bytes()) == rows, 'recovered wire differs from oracle')
        expected = dump(dict(zip(('atoms', 'bonds', 'stereo'), rows)))
        require(dump(json.loads((pack/'first.json').read_bytes())) == expected, 'recovered JSON differs')


def run_command(name, args, evidence, timeout):
    command = [os.fspath(arg) for arg in args]
    try:
        result = subprocess.run(command, cwd=ROOT, capture_output=True, timeout=timeout)
    except subprocess.TimeoutExpired as error:
        evidence.append(dict(name=name, command=command, exit_status='timeout',
                             stdout=(error.stdout or b'').decode(errors='replace'),
                             stderr=(error.stderr or b'').decode(errors='replace')))
        raise
    evidence.append(dict(name=name, command=command, exit_status=result.returncode,
                         stdout=result.stdout.decode(errors='replace'), stderr=result.stderr.decode(errors='replace')))
    return result


def environment():
    cgroup = Path('/sys/fs/cgroup')
    limits = {name: (cgroup/name).read_text().strip() if (cgroup/name).is_file() else 'unknown'
              for name in ('cpu.max', 'memory.max', 'pids.max')}
    network = 'unknown'
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM):
            network = 'socket creation available; workload performs zero network I/O'
    except PermissionError:
        network = 'IPv4 socket creation denied'
    return dict(machine=platform.node(), architecture=platform.machine(), platform=platform.platform(),
                process_platform=sys.platform, host_platform='unknown', image_id='unknown',
                python=platform.python_version(), limits=limits, network=network,
                module_path=smw.__file__, source_root=str(ROOT))


def verify(directory, report):
    deadline = time.monotonic()+600
    require(Path(smw.__file__).resolve().is_relative_to(ROOT), 'library imported outside checkout')
    sources = sorted([*ROOT.glob('stereo_molecule_wire/*.py'), *ROOT.glob('tests/*.py'),
                      *ROOT.glob('tools/*.py'), *ROOT.glob('*.md')])
    report['source_sha256'] = hashlib.sha256(dump({str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                                                  for path in sources})).hexdigest()
    for path in sources:
        if path.suffix == '.py':
            compile(path.read_bytes(), str(path), 'exec')
    evidence = report['processes']
    args = [PYTHON, '-B', '-m', 'unittest', 'discover', '-s', 'tests', '-v']
    tests = run_command('unit tests', args, evidence, min(90, remaining(deadline)))
    require(tests.returncode == 0, 'unit tests failed')
    report['checks'].extend(dict(name=name, passed=True) for name in ('source compilation and checkout import',
                            'golden vectors, oracle and CLI', 'malformed inputs, bounds, termination and reset'))
    packs = fixtures()
    report['workload'] = dict(records=16, concurrency=2, warmup=1, repetitions=3, seed=SEED,
                              atoms_per_pack=448, bonds_per_pack=384, stereo_bonds_per_pack=32,
                              input_sha256=hashlib.sha256(dump([(rows, sorted(mapping.items()), anchor)
                                                              for rows, mapping, anchor in packs])).hexdigest())
    recovery(directory/'recovery', packs, evidence, deadline)
    report['checks'].append(dict(name='SIGKILL during file write, contention, old target and restart', passed=True))
    report['rounds'] = []
    for i in range(4):
        result = workload_round(directory/f'round-{i}', packs, evidence, deadline)
        report['rounds'].append(dict(warmup=i == 0, **result))
    report['checks'].append(dict(name='overlapping independent mixed workers and per-pack oracle', passed=True))
    formal = report['rounds'][1:]
    unit_scale = {'linux': 1, 'darwin': 1024}.get(sys.platform)
    require(unit_scale is not None, 'unknown ru_maxrss unit')
    values = [rss/unit_scale for trial in formal for rss in trial['raw_rss']]
    require(len(values) == 6 and all(math.isfinite(v) and v > 0 for v in values), 'invalid RSS')
    rate = statistics.median(trial['throughput'] for trial in formal)
    require(math.isfinite(rate) and rate > 0, 'invalid throughput')
    report['rss_scope'] = 'maximum lifecycle wait4 ru_maxrss of six measured worker PIDs, converted to KiB'
    report['measurements'] = [dict(name='throughput', value=rate, unit='packs/s'),
                              dict(name='peak_rss', value=max(values), unit='KiB')]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report-dir', type=Path)
    args = parser.parse_args()
    report = dict(kind='systems-baseline-v1', command=[*COMMAND, *sys.argv[1:]], environment=environment(),
                  checks=[], processes=[])
    status = 1
    try:
        with tempfile.TemporaryDirectory(prefix='smw-baseline-') as directory:
            verify(Path(directory), report)
        status = 0
    except Exception:
        report['failure'] = traceback.format_exc()
        print(report['failure'], file=sys.stderr)
    report['exit_status'] = status
    payload = dump(report).decode('ascii')
    if args.report_dir is not None:
        args.report_dir.mkdir(parents=True, exist_ok=True)
        (args.report_dir/'report.json').write_text(payload+'\n', encoding='ascii')
        (args.report_dir/'report.sha256').write_text(hashlib.sha256((payload+'\n').encode()).hexdigest()+'\n')
    print(payload, flush=True)
    return status


if __name__ == '__main__':
    raise SystemExit(main())
