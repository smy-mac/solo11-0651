"""Executable offline regression for the SMW1 bit-repair capability.

Reproduces, fully locally and with stdlib only, the three recipient outcomes the task
requires:

1. **rejection** -- the seed-43127, 4096 neutral carbon-12 atom sample has two eligible
   one/two-bit recoveries; ``repair`` exits with ``repair_ambiguous`` (code 2) and the
   live target is left byte-untouched;
2. **preservation** -- while a repair input pipe is paused, the existing ``encode``
   delivers another file to the same target; the repair reports ``repair_conflict``
   (code 4) and keeps the later delivery.  A SIGKILL before replacement likewise keeps
   the old target and a re-sent copy completes publication;
3. **usable delivery** -- the repository fixed vectors and the 16 seed-43127 baseline
   structures (448 atoms / 384 bonds / 32 double-bond marks each) are repaired
   byte-identically; the delivered files are then renumbered with each sample's map and
   the oracle checks atoms, bonds and both stereo marker classes.

The memory protocol from the task is implemented with ``tools/repair_mem_probe.py``:
one warmup round followed by three measured rounds, each in a fresh process with a fresh
target; tracemalloc starts after entry-module import and before the request.  The maximum
peak Python allocation of the three formal rounds must be at most 12 MiB.

Exit status is 0 only when every check passes.  The last stdout line is a JSON report;
with ``--report-dir`` the report and its SHA-256 are also saved there.
"""
import argparse
import fcntl
import hashlib
import importlib.util
import io
import json
import os
import platform
import random
import select
import signal
import struct
import subprocess
import sys
import tempfile
import termios
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for inserted in (str(ROOT), str(ROOT / 'tests'), str(ROOT / 'tools')):
    if inserted not in sys.path:
        sys.path.insert(0, inserted)

from oracle import interpret, relabel  # noqa: E402
from stereo_molecule_wire import Graph, encode  # noqa: E402
from stereo_molecule_wire.__main__ import main as cli_main  # noqa: E402
from stereo_molecule_wire.repair import RepairConflict, repair_request  # noqa: E402

PYTHON = sys.executable or '/proc/self/exe'
SEED = 43127
MEM_LIMIT = 12 * 1024 * 1024
PROBE = ROOT / 'tools' / 'repair_mem_probe.py'

TETRA_JSON = (b'{"atoms":[[10,6,0,0,1],[20,1,0,0,0],[30,9,0,0,0],[40,17,0,0,0],[50,35,0,0,0]],'
              b'"bonds":[[10,20,1],[10,30,1],[10,40,1],[10,50,1]],"stereo":[]}\n')


class RegressionFailure(AssertionError):
    pass


def require(condition, message):
    if not condition:
        raise RegressionFailure(message)


def log(message):
    print(f'[repair-regression] {message}', file=sys.stderr, flush=True)


def dump(value):
    return json.dumps(value, separators=(',', ':'), sort_keys=True).encode('ascii')


def run_cli(*args, input=None, timeout=180):
    return subprocess.run([PYTHON, '-B', '-m', 'stereo_molecule_wire', *map(str, args)],
                          input=input, capture_output=True, timeout=timeout, cwd=str(ROOT))


def flip_first_two_payload(wire):
    bad = bytearray(wire)
    bad[16] ^= 1
    bad[17] ^= 1
    return bytes(bad)


def read_signal(fd, timeout=15.0):
    if not select.select([fd], [], [], timeout)[0]:
        raise RegressionFailure('synchronization signal timeout')
    data = os.read(fd, 256)
    if not data:
        raise RegressionFailure('synchronization pipe closed')
    return data


def close_fds(*fds):
    for fd in fds:
        try:
            os.close(fd)
        except OSError:
            pass


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Section 1: repository fixed vectors, including the byte-17/18 story vector
# ---------------------------------------------------------------------------

def check_fixed_vectors_real(work, report):
    from test_smw import VECTORS
    directory = work / 'vectors'
    directory.mkdir(exist_ok=True)
    story = flip_first_two_payload(VECTORS[0])
    story_bad = directory / 'story-bad.smw'
    story_bad.write_bytes(story)
    rejected = run_cli('verify', story_bad)
    require(rejected.returncode != 0, 'existing verify must reject the story copy')
    require(b'field_range' in rejected.stderr,
            f'verify category unexpected: {rejected.stderr!r}')
    for index, vector in enumerate(VECTORS):
        bad_path = directory / f'v{index}-bad.smw'
        fixed_path = directory / f'v{index}-fixed.smw'
        bad_path.write_bytes(flip_first_two_payload(vector))
        result = run_cli('repair', bad_path, '-o', fixed_path)
        require(result.returncode == 0, f'vector {index} repair failed: {result.stderr!r}')
        require(fixed_path.read_bytes() == vector, f'vector {index} repair not byte-identical')
        require(run_cli('verify', fixed_path).returncode == 0, f'vector {index} verify failed')
        report['checks'].append(f'fixed vector {index}: unique byte-identical repair')
    module_out = directory / 'v0-module.smw'
    module_proc = subprocess.run(
        [PYTHON, '-B', '-m', 'stereo_molecule_wire.repair', story_bad, '-o', module_out],
        capture_output=True, timeout=60, cwd=str(ROOT))
    require(module_proc.returncode == 0, f'module entry failed: {module_proc.stderr!r}')
    require(module_out.read_bytes() == VECTORS[0], 'module entry output mismatch')
    report['checks'].append('python -m stereo_molecule_wire.repair entry works')
    return VECTORS[1]  # TETRA bytes used as the "another delivery" contender


# ---------------------------------------------------------------------------
# Section 2: 16 seed-43127 baseline structures + renumber oracle verification
# ---------------------------------------------------------------------------

def check_seed_packs(work, report):
    vb = load_module('verify_baseline', ROOT / 'tools' / 'verify_baseline.py')
    packs = vb.fixtures()
    require(len(packs) == 16, 'expected 16 baseline packs')
    seed_root = work / 'seed'
    seed_root.mkdir()
    summary = []
    pack0_canonical = None
    pack0_bad = None
    for index, (rows, mapping, anchor) in enumerate(packs):
        atoms, bonds, marks = rows
        require((len(atoms), len(bonds), len(marks)) == (448, 384, 32),
                f'pack {index} scale {len(atoms)}/{len(bonds)}/{len(marks)}')
        pack_dir = seed_root / str(index)
        pack_dir.mkdir()
        input_json = pack_dir / 'input.json'
        map_json = pack_dir / 'map.json'
        input_json.write_bytes(dump(dict(zip(('atoms', 'bonds', 'stereo'), rows))))
        map_json.write_bytes(dump(sorted(mapping.items())))

        encoded = pack_dir / 'canonical.smw'
        result = run_cli('encode', input_json, '-o', encoded)
        require(result.returncode == 0, f'pack {index} encode failed: {result.stderr!r}')
        canonical = encoded.read_bytes()
        oracle_rows = interpret(canonical)
        require(oracle_rows == (tuple(sorted(atoms)), tuple(sorted(bonds)), tuple(sorted(marks))),
                f'pack {index} canonical wire disagrees with oracle')

        bad_path = pack_dir / 'bad.smw'
        repaired = pack_dir / 'repaired.smw'
        bad_path.write_bytes(flip_first_two_payload(canonical))
        started = time.monotonic()
        repair_result = run_cli('repair', bad_path, '-o', repaired, timeout=120)
        repair_seconds = time.monotonic() - started
        require(repair_result.returncode == 0,
                f'pack {index} repair failed rc={repair_result.returncode}: {repair_result.stderr!r}')
        require(repaired.read_bytes() == canonical,
                f'pack {index} repair product is not byte-identical to the original')

        renumbered = pack_dir / 'renumbered.smw'
        ren_result = run_cli('renumber', repaired, map_json, '-o', renumbered)
        require(ren_result.returncode == 0,
                f'pack {index} renumber failed: {ren_result.stderr!r}')
        actual = interpret(renumbered.read_bytes())
        expected = relabel(atoms, bonds, marks, mapping)
        require(actual == expected, f'pack {index} renumbered oracle mismatch')

        # Explicitly account for the two stereo marker classes.
        tetra_markers = sum(1 for atom in expected[0] if atom[4] in (1, 2))
        double_markers = len(expected[2])
        require(tetra_markers == 32 and double_markers == 32,
                f'pack {index} marker counts tetra={tetra_markers} double={double_markers}')
        decoded_json = pack_dir / 'renumbered.json'
        decode_result = run_cli('decode', renumbered, '-o', decoded_json)
        require(decode_result.returncode == 0, f'pack {index} decode failed')
        require(json.loads(decoded_json.read_bytes()) == json.loads(
            dump(dict(zip(('atoms', 'bonds', 'stereo'), expected)))),
            f'pack {index} renumbered JSON mismatch')

        summary.append(dict(index=index, bytes=len(canonical), repair_seconds=round(repair_seconds, 3),
                            tetra_markers=tetra_markers, double_markers=double_markers))
        report['checks'].append(f'seed pack {index}: byte-identical repair + renumber oracle')
        if index == 0:
            pack0_canonical = canonical
            pack0_bad = bad_path
    report['seed_packs'] = dict(records=16, seed=SEED, summary=summary)
    return seed_root, pack0_canonical, pack0_bad


# ---------------------------------------------------------------------------
# Section 3: the ambiguous 4096-atom memory sample
# ---------------------------------------------------------------------------

def check_ambiguous_sample(work, report):
    from stereo_molecule_wire.repair import find_valid_repairs
    directory = work / 'big'
    directory.mkdir()
    rng = random.Random(SEED)
    ids = rng.sample(range(2 ** 30, 2 ** 31), 4096)
    big_json = directory / 'big.json'
    big_json.write_bytes(dump({'atoms': [[atom_id, 6, 12, 0, 0] for atom_id in ids],
                               'bonds': [], 'stereo': []}))
    original_path = directory / 'big-orig.smw'
    encoded = run_cli('encode', big_json, '-o', original_path, timeout=120)
    require(encoded.returncode == 0, f'big sample encode failed: {encoded.stderr!r}')
    original = original_path.read_bytes()
    oracle = interpret(original)
    require(len(oracle[0]) == 4096 and not oracle[1] and not oracle[2], 'big sample shape')

    bad = flip_first_two_payload(original)
    bad_path = directory / 'big-bad.smw'
    bad_path.write_bytes(bad)

    candidates = find_valid_repairs(bad, limit=2)
    require(len(candidates) == 2, f'expected 2 eligible repairs, got {len(candidates)}')
    require(original in candidates, 'true repair missing from candidate set')
    report['ambiguous_sample'] = dict(atoms=4096, file_bytes=len(bad),
                                      eligible_candidates=len(candidates),
                                      second_candidate_bytes=len(candidates[1]))

    target = directory / 'live.smw'
    sentinel = b'ambiguity-sentinel-preserve'
    target.write_bytes(sentinel)
    result = run_cli('repair', bad_path, '-o', target, timeout=180)
    require(result.returncode == 2, f'ambiguity rc={result.returncode}: {result.stderr!r}')
    require(b'repair_ambiguous' in result.stderr, f'ambiguity category: {result.stderr!r}')
    require(target.read_bytes() == sentinel, 'ambiguous repair modified the live target')
    require(not list(directory.glob('.smw1-*.stage')), 'staging left after ambiguity')
    report['checks'].append('4096-atom sample: repair_ambiguous (exit 2), target preserved')
    return bad_path


# ---------------------------------------------------------------------------
# Section 4: explicit framing / limit / no-result failures
# ---------------------------------------------------------------------------

def check_framing_failures(work, report, tetra_bytes):
    from test_smw import VECTORS
    directory = work / 'framing'
    directory.mkdir()
    target = directory / 'live.smw'
    target.write_bytes(b'old')
    none_bad = bytearray(VECTORS[0])
    for offset in (16, 17, 18):
        none_bad[offset] ^= 1
    cases = [
        ('truncated', VECTORS[0][:25], b'truncated', 1),
        ('truncated-header', VECTORS[0][:10], b'truncated', 1),
        ('trailing', VECTORS[0] + b'x', b'trailing_bytes', 1),
        ('over-payload-limit',
         struct.pack('<4sHHIHH', b'SMW1', 1, 0, 131073, 0, 0), b'payload_length', 1),
        ('over-count', struct.pack('<4sHHIHH', b'SMW1', 4097, 0, 0, 0, 0), b'count_limit', 1),
        ('bad-magic', b'XXXX' + VECTORS[0][4:], b'magic', 1),
        ('no-candidate-three-flips', bytes(none_bad), b'repair_no_candidate', 3),
    ]
    for name, data, category, code in cases:
        path = directory / f'{name}.smw'
        path.write_bytes(data)
        result = run_cli('repair', path, '-o', target)
        require(result.returncode == code,
                f'{name}: rc={result.returncode} expected {code}; stderr={result.stderr!r}')
        require(category in result.stderr,
                f'{name}: category {category!r} not in {result.stderr!r}')
        require(target.read_bytes() == b'old', f'{name}: target changed')
        report['checks'].append(f'framing/failure {name}: exit {code} {category.decode()}')
    # Sanity: the contender payload used by the contention sections really is TETRA.
    require(tetra_bytes == VECTORS[1], 'contender fixture is not the TETRA vector')


# ---------------------------------------------------------------------------
# Section 5a: gated in-process repair vs a real cooperative encode contender
# ---------------------------------------------------------------------------

def check_gated_contention(work, report, tetra_bytes, ring_bytes):
    directory = work / 'contend-gated'
    directory.mkdir()
    target = directory / 'target.smw'
    empty = io.BytesIO()
    encode(Graph(), empty)
    old_bytes = empty.getvalue()
    target.write_bytes(old_bytes)

    ready_r, ready_w = os.pipe()
    hold_r, hold_w = os.pipe()
    status_r, status_w = os.pipe()
    pid = os.fork()
    if pid == 0:
        close_fds(ready_r, hold_w, status_r)

        class GateSource:
            def __init__(self, data):
                self.data = data
                self.offset = 0
                self.primed = False

            def read(self, size):
                if not self.primed:
                    self.primed = True
                    os.write(ready_w, b'R')
                    os.read(hold_r, 1)  # pause until the parent releases the input
                if self.offset >= len(self.data):
                    return b''
                chunk = self.data[self.offset:self.offset + min(size, 4096)]
                self.offset += len(chunk)
                return chunk

        outcome = b'OK'
        try:
            repair_request(GateSource(ring_bytes), str(target), inputs=set())
        except RepairConflict:
            outcome = b'repair_conflict'
        except BaseException as error:  # noqa: BLE001
            outcome = ('ERROR:' + getattr(error, 'category', type(error).__name__)).encode()
        try:
            os.write(status_w, outcome)
        finally:
            close_fds(ready_w, hold_r, status_w)
        os._exit(0)

    close_fds(ready_w, hold_r, status_w)
    try:
        require(read_signal(ready_r) == b'R', 'gated repair never started reading')
        tetra_json = directory / 'tetra.json'
        tetra_json.write_bytes(TETRA_JSON)
        contender = run_cli('encode', tetra_json, '-o', target)
        require(contender.returncode == 0, f'concurrent encode failed: {contender.stderr!r}')
        require(target.read_bytes() == tetra_bytes, 'concurrent delivery content mismatch')
        os.write(hold_w, b'G')
        status = read_signal(status_r, timeout=30)
        _pid, wait_status = os.waitpid(pid, 0)
        require(os.waitstatus_to_exitcode(wait_status) == 0, 'gated child crashed')
        require(status == b'repair_conflict', f'expected repair_conflict, got {status!r}')
        require(target.read_bytes() == tetra_bytes, 'conflict repair overwrote later delivery')
        require(not list(directory.glob('.smw1-*.stage')), 'stage leftover after conflict')
        report['contention']['gated_pipe'] = 'repair_conflict; later encode preserved'
        report['checks'].append('paused gated repair + concurrent encode: repair_conflict, target preserved')

        # Re-sending the same unique copy with no contender completes publication.
        bad_path = directory / 'ring-bad.smw'
        bad_path.write_bytes(flip_first_two_payload(ring_bytes))
        again = run_cli('repair', bad_path, '-o', target)
        require(again.returncode == 0, f'resend repair failed: {again.stderr!r}')
        require(target.read_bytes() == ring_bytes, 'resend did not deliver unique repair')
        report['checks'].append('same copy re-sent without contention publishes the unique repair')
    finally:
        close_fds(ready_r, hold_r, status_r)
        try:
            os.waitpid(pid, os.WNOHANG)
        except ChildProcessError:
            pass


# ---------------------------------------------------------------------------
# Section 5b: real CLI over a real paused stdin pipe (FIONREAD synchronization)
# ---------------------------------------------------------------------------

def pipe_drained(fd, timeout=10.0):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        try:
            buffer = bytearray(4)
            fcntl.ioctl(fd, termios.FIONREAD, buffer, True)
            if struct.unpack('i', buffer)[0] == 0:
                return True
        except OSError:
            time.sleep(0.5)
            return True
        time.sleep(0.02)
    return False


def check_real_stdin_pipe_contention(work, report, seed_root, tetra_bytes):
    directory = work / 'contend-stdin'
    directory.mkdir()
    target = directory / 'target.smw'
    target.write_bytes(b'pipe-old-target')
    pack0_bad = seed_root / '0' / 'bad.smw'
    data = pack0_bad.read_bytes()
    first = data[:200]
    rest = data[200:]

    proc = subprocess.Popen(
        [PYTHON, '-B', '-m', 'stereo_molecule_wire', 'repair', '-', '-o', str(target)],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=str(ROOT))
    try:
        proc.stdin.write(first)
        proc.stdin.flush()
        require(pipe_drained(proc.stdin.fileno()), 'paused pipe phase not consumed')
        # Repair is now blocked waiting for the remainder; deliver another structure.
        tetra_json = directory / 'tetra.json'
        tetra_json.write_bytes(TETRA_JSON)
        contender = run_cli('encode', tetra_json, '-o', target)
        require(contender.returncode == 0, f'stdin scenario contender failed: {contender.stderr!r}')
        require(target.read_bytes() == tetra_bytes, 'stdin scenario contender target mismatch')
        proc.stdin.write(rest)
        proc.stdin.flush()
        proc.stdin.close()
        err = proc.stderr.read()
        proc.stdout.read()
        proc.wait(timeout=120)
        require(proc.returncode == 4,
                f'real pipe repair rc={proc.returncode} expected 4; stderr={err!r}')
        require(b'repair_conflict' in err, f'real pipe category: {err!r}')
        require(target.read_bytes() == tetra_bytes, 'real pipe conflict lost later delivery')
        report['contention']['real_stdin_pipe'] = 'exit 4 repair_conflict; later encode preserved'
        report['checks'].append('real paused stdin pipe + concurrent encode: exit 4 conflict, target preserved')
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait(timeout=10)


# ---------------------------------------------------------------------------
# Section 6: SIGKILL during staging preserves the old target; rerun completes
# ---------------------------------------------------------------------------

def check_sigkill_restart(work, report, seed_root, pack0_canonical):
    directory = work / 'restart'
    directory.mkdir()
    target = directory / 'target.smw'
    empty = io.BytesIO()
    encode(Graph(), empty)
    old_bytes = empty.getvalue()
    target.write_bytes(old_bytes)
    bad_path = seed_root / '0' / 'bad.smw'

    ready_r, ready_w = os.pipe()
    hold_r, hold_w = os.pipe()
    pid = os.fork()
    if pid == 0:
        close_fds(ready_r, hold_w)

        def checkpoint():
            os.write(ready_w, b'R')
            os.read(hold_r, 1)

        try:
            code = cli_main(['repair', str(bad_path), '-o', str(target)], checkpoint=checkpoint)
            os._exit(code)
        except BaseException:  # noqa: BLE001
            traceback.print_exc()
            os._exit(99)

    close_fds(ready_w, hold_r)
    try:
        require(read_signal(ready_r) == b'R', 'repair did not reach the staging write')
        stages = list(directory.glob('.smw1-*.stage'))
        require(len(stages) == 1 and stages[0].stat().st_size > 0,
                f'expected one non-empty stage, got {stages}')
        require(target.read_bytes() == old_bytes, 'old target changed before replacement')
        os.kill(pid, signal.SIGKILL)
        _pid, wait_status = os.waitpid(pid, 0)
        require(os.waitstatus_to_exitcode(wait_status) == -signal.SIGKILL, 'child was not SIGKILLed')
        require(target.read_bytes() == old_bytes, 'old target not preserved after SIGKILL')
        require(len(list(directory.glob('.smw1-*.stage'))) == 1, 'stale staging missing')
        report['checks'].append('SIGKILL before replace: old target and stale stage preserved')

        restarted = run_cli('repair', bad_path, '-o', target, timeout=120)
        require(restarted.returncode == 0, f'restart repair failed: {restarted.stderr!r}')
        require(target.read_bytes() == pack0_canonical, 'restarted repair output mismatch')
        require(not list(directory.glob('.smw1-*.stage')), 'stale stage was not cleaned')
        report['checks'].append('re-sent copy after SIGKILL publishes the unique repair')
    finally:
        close_fds(ready_r, hold_r, hold_w)
        try:
            os.waitpid(pid, os.WNOHANG)
        except ChildProcessError:
            pass


# ---------------------------------------------------------------------------
# Section 7: tracemalloc memory protocol (warmup + 3 fresh measured rounds)
# ---------------------------------------------------------------------------

def read_probe_report(proc_stdout):
    lines = [line for line in proc_stdout.decode().splitlines() if line.strip()]
    require(bool(lines), 'memory probe produced no JSON')
    return json.loads(lines[-1])


def check_memory_rounds(work, report, big_bad):
    directory = work / 'memory'
    directory.mkdir()
    rounds = [('warmup', directory / 'warm-target')]
    rounds += [(f'round-{index}', directory / f'mem-target-{index}') for index in range(3)]
    measurements = []
    report['memory'] = dict(probe=str(PROBE), limit_bytes=MEM_LIMIT, rounds=[])
    for name, target in rounds:
        target.write_bytes(b'MEM-ROUND-SENTINEL')  # a fresh target per round
        started = time.monotonic()
        proc = subprocess.run([PYTHON, '-B', str(PROBE), str(big_bad), str(target)],
                              capture_output=True, timeout=300, cwd=str(ROOT))
        elapsed = time.monotonic() - started
        require(proc.returncode == 0, f'probe {name} process failed: {proc.stderr.decode(errors="replace")}')
        info = read_probe_report(proc.stdout)
        require(info.get('exit_code') == 2, f'probe {name} unexpected outcome {info}')
        require(target.read_bytes() == b'MEM-ROUND-SENTINEL', f'{name} target was modified')
        peak = int(info['peak_bytes'])
        record = dict(round=name, peak_bytes=peak, peak_mib=round(peak / 1024 / 1024, 3),
                      seconds=round(elapsed, 2))
        report['memory']['rounds'].append(record)
        log(f'{name}: peak={peak} bytes ({record["peak_mib"]} MiB) {record["seconds"]}s')
        if name != 'warmup':
            measurements.append(peak)
    maximum = max(measurements)
    report['memory']['max_peak_bytes'] = maximum
    report['memory']['max_peak_mib'] = round(maximum / 1024 / 1024, 3)
    require(maximum <= MEM_LIMIT, f'max tracemalloc peak {maximum} exceeds 12 MiB')
    report['checks'].append(f'memory: three-round max peak {maximum} bytes <= 12 MiB')


def environment_report():
    cgroup = Path('/sys/fs/cgroup')
    limits = {}
    for name in ('cpu.max', 'memory.max', 'pids.max'):
        path = cgroup / name
        try:
            limits[name] = path.read_text().strip()
        except OSError:
            limits[name] = 'unknown'
    return dict(python=platform.python_version(), executable=PYTHON,
                platform=platform.platform(), machine=platform.machine(),
                cpu_count=os.cpu_count(), cgroup=limits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report-dir', type=Path)
    parser.add_argument('--keep', type=Path, help='keep and use this working directory')
    parser.add_argument('--skip-units', action='store_true', help='skip the unittest discovery step')
    parser.add_argument('--skip-memory', action='store_true', help='skip the tracemalloc rounds')
    args = parser.parse_args()

    report = dict(kind='smw-repair-regression-v1', seed=SEED,
                  command=[PYTHON, '-B', 'tools/repair_regression.py'],
                  environment=environment_report(), checks=[], contention={}, status=1)
    status = 1
    try:
        if not args.skip_units:
            log('running full unittest discovery')
            units = subprocess.run([PYTHON, '-B', '-m', 'unittest', 'discover', '-s', 'tests'],
                                   capture_output=True, timeout=300, cwd=str(ROOT))
            require(units.returncode == 0,
                    f'unittest discovery failed:\n{units.stderr.decode(errors="replace")[-4000:]}')
            report['checks'].append('unittest discover -s tests: all tests pass')

        if args.keep is not None:
            work = args.keep.resolve()
            work.mkdir(parents=True, exist_ok=True)
            cleanup = False
        else:
            work = Path(tempfile.mkdtemp(prefix='smw-repair-regression-'))
            cleanup = True
        report['workdir'] = str(work)
        try:
            tetra_bytes = check_fixed_vectors_real(work, report)
            ring_bytes = None
            from test_smw import VECTORS
            ring_bytes = VECTORS[0]
            seed_root, pack0_canonical, pack0_bad = check_seed_packs(work, report)
            big_bad = check_ambiguous_sample(work, report)
            check_framing_failures(work, report, tetra_bytes)
            check_gated_contention(work, report, tetra_bytes, ring_bytes)
            check_real_stdin_pipe_contention(work, report, seed_root, tetra_bytes)
            check_sigkill_restart(work, report, seed_root, pack0_canonical)
            if not args.skip_memory:
                check_memory_rounds(work, report, big_bad)
            status = 0
        finally:
            if cleanup:
                import shutil
                shutil.rmtree(work, ignore_errors=True)
        report['exit_status'] = status
    except Exception:  # noqa: BLE001
        report['failure'] = traceback.format_exc()
        print(report['failure'], file=sys.stderr)
        report['exit_status'] = 1

    payload = dump(report).decode('ascii')
    if args.report_dir is not None:
        args.report_dir.mkdir(parents=True, exist_ok=True)
        (args.report_dir / 'repair-regression-report.json').write_text(payload + '\n', encoding='ascii')
        (args.report_dir / 'repair-regression-report.sha256').write_text(
            hashlib.sha256((payload + '\n').encode()).hexdigest() + '\n', encoding='ascii')
    print(payload, flush=True)
    return report.get('exit_status', 1)


if __name__ == '__main__':
    raise SystemExit(main())
