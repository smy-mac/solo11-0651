"""Named entry point for the SMW1 bit-repair executable regression.

Thin wrapper around :mod:`repair_regression` so recipients and CI can run the
task-facing regression under the repository's ``tools/verify_*`` naming convention::

    python3 -B tools/verify_repair.py --report-dir /tmp/smw-repair-report

The wrapper only adjusts ``sys.path``; all checks and the tracemalloc memory protocol
live in ``tools/repair_regression.py`` and ``tools/repair_mem_probe.py``.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / 'tools') not in sys.path:
    sys.path.insert(0, str(ROOT / 'tools'))

from repair_regression import main  # noqa: E402

if __name__ == '__main__':
    raise SystemExit(main())
