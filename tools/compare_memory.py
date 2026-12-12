#!/usr/bin/env python3
"""Frozen-vs-modified tracemalloc peak comparison for the 64-slot receiver.

Method (fixed by the task):

* the frozen side is a pristine ``git archive HEAD`` snapshot of this checkout
  (the verified V2 baseline); the modified side is the working tree;
* both sides run the SAME ``tools/memory_receiver.py`` protocol with the same
  seed-43127 canonical bytes and independent oracle expectations; only the
  imported ``stereo_molecule_wire`` package differs (selected via ``--root``);
* each side gets one warmup round and then three measured rounds, each in a
  brand-new interpreter process;
* the gate is ``max(modified peaks) <= 0.35 * max(frozen peaks)``.

The machine/cgroup already provides the prescribed 2 CPUs / 2048 MiB / 128
PIDs; this driver records the detectable environment facts.  Exit status is
0 when the gate passes, 1 otherwise.
"""
import argparse
import hashlib
import io
import json
import os
import platform
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HARNESS = ROOT / 'tools' / 'memory_receiver.py'
GATE = 0.35


def dump(value):
    return json.dumps(value, separators=(',', ':'), sort_keys=True).encode('ascii')


def cgroup_facts():
    facts = {}
    cgroup = Path('/sys/fs/cgroup')
    for name in ('cpu.max', 'memory.max', 'pids.max'):
        path = cgroup / name
        facts[name] = path.read_text().strip() if path.is_file() else 'unknown'
    return facts


def frozen_snapshot(destination):
    """Extract the committed baseline (HEAD) into destination."""
    proc = subprocess.run(['git', 'archive', '--format=tar', 'HEAD'],
                          cwd=ROOT, stdout=subprocess.PIPE, check=True)
    with tarfile.open(fileobj=io.BytesIO(proc.stdout), mode='r:') as archive:
        archive.extractall(destination)
    marker = destination / 'stereo_molecule_wire' / 'wire.py'
    if not marker.is_file():
        raise RuntimeError('frozen snapshot incomplete')
    return marker.read_bytes()


def run_round(root, round_name, timeout):
    command = [sys.executable or '/proc/self/exe', '-B', str(HARNESS), '--root', str(root)]
    started = time.monotonic()
    result = subprocess.run(command, cwd=str(ROOT), capture_output=True, timeout=timeout)
    elapsed = time.monotonic() - started
    stdout = result.stdout.decode('utf-8', errors='replace')
    stderr = result.stderr.decode('utf-8', errors='replace')
    report = None
    for line in reversed(stdout.splitlines()):
        line = line.strip()
        if line.startswith('{'):
            try:
                report = json.loads(line)
                break
            except json.JSONDecodeError:
                continue
    if result.returncode != 0 or report is None:
        raise RuntimeError(
            f'{round_name} failed (exit {result.returncode}) for root={root}\n'
            f'stdout:\n{stdout[-4000:]}\nstderr:\n{stderr[-4000:]}')
    report['_round_name'] = round_name
    report['_elapsed_seconds'] = round(elapsed, 3)
    report['_returncode'] = result.returncode
    report['_stderr_tail'] = stderr.strip().splitlines()[-3:] if stderr.strip() else []
    return report


def run_variant(label, root, rounds, warmup, timeout):
    warmup_reports = []
    for index in range(warmup):
        warmup_reports.append(run_round(root, f'{label}-warmup-{index+1}', timeout))
    measured = [run_round(root, f'{label}-round-{index+1}', timeout)
                for index in range(rounds)]
    peaks = [report['peak_bytes'] for report in measured]
    return dict(label=label, root=str(root), warmup_peaks=[r['peak_bytes'] for r in warmup_reports],
                rounds=measured, peaks=peaks, max_peak=max(peaks),
                wire_sha256=measured[0]['wire_bytes_sha256'],
                fixture_sha256=measured[0]['fixture_sha256'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rounds', type=int, default=3)
    parser.add_argument('--warmup', type=int, default=1)
    parser.add_argument('--timeout', type=int, default=300)
    parser.add_argument('--report-dir', type=Path)
    parser.add_argument('--frozen-root', type=Path,
                        help='use an existing frozen checkout instead of git archive HEAD')
    args = parser.parse_args()

    if args.report_dir is not None:
        args.report_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix='smw-memory-compare-') as temp:
        temp_path = Path(temp)
        if args.frozen_root is not None:
            frozen_root = args.frozen_root.resolve()
            frozen_wire = (frozen_root / 'stereo_molecule_wire' / 'wire.py').read_bytes()
        else:
            frozen_root = temp_path / 'frozen'
            frozen_root.mkdir()
            frozen_wire = frozen_snapshot(frozen_root)
        modified_root = ROOT
        modified_wire = (ROOT / 'stereo_molecule_wire' / 'wire.py').read_bytes()
        frozen_sha = hashlib.sha256(frozen_wire).hexdigest()
        modified_sha = hashlib.sha256(modified_wire).hexdigest()

        print(f'frozen root : {frozen_root} (wire.py sha256 {frozen_sha[:16]})')
        print(f'modified   : {modified_root} (wire.py sha256 {modified_sha[:16]})')
        print(f'python      : {platform.python_version()} on {platform.platform()}')
        print(f'cgroup      : {json.dumps(cgroup_facts(), sort_keys=True)}')
        print('-' * 72, flush=True)

        frozen = run_variant('frozen', frozen_root, args.rounds, args.warmup, args.timeout)
        print(f"frozen  warmup={[p for p in frozen['warmup_peaks']]}")
        print(f"frozen  rounds={frozen['peaks']} max={frozen['max_peak']}")
        print('-' * 72, flush=True)
        modified = run_variant('modified', modified_root, args.rounds, args.warmup, args.timeout)
        print(f"modified warmup={[p for p in modified['warmup_peaks']]}")
        print(f"modified rounds={modified['peaks']} max={modified['max_peak']}")

    if frozen['wire_sha256'] != modified['wire_sha256']:
        raise SystemExit('prepared canonical wire bytes differ between variants; comparison invalid')
    ratio = modified['max_peak'] / frozen['max_peak']
    passed = ratio <= GATE
    report = dict(kind='smw-memory-comparison-v1', gate=GATE,
                  python=platform.python_version(), platform=platform.platform(),
                  cgroup=cgroup_facts(), seed=43127, slots=64,
                  frozen=frozen, modified=modified,
                  frozen_wire_sha256=frozen['wire_sha256'],
                  frozen_wire_source_sha256=frozen_sha,
                  modified_wire_source_sha256=modified_sha,
                  ratio_max_over_max=ratio, passed=passed,
                  criterion='modified_max_of_3 <= 0.35 * frozen_max_of_3')
    payload = dump(report).decode('ascii')
    print('-' * 72)
    print(f'ratio max(modified)/max(frozen) = {ratio:.4f}  gate <= {GATE:.2f}  -> '
          f'{"PASS" if passed else "FAIL"}')
    if args.report_dir is not None:
        (args.report_dir / 'memory-comparison.json').write_text(payload + '\n', encoding='ascii')
        (args.report_dir / 'memory-comparison.sha256').write_text(
            hashlib.sha256((payload + '\n').encode()).hexdigest() + '\n', encoding='ascii')
        print(f'report written to {args.report_dir / "memory-comparison.json"}')
    else:
        print(payload)
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
