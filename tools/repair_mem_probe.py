"""Fresh-process tracemalloc probe for a single repair request.

Measurement protocol required by the offline regression:

* the entry modules are imported first;
* ``tracemalloc`` starts only after that import and immediately before the request;
* the request runs from opening the input until the CLI entry returns;
* stdout gets one JSON object ``{"peak_bytes": ..., "exit_code": ...}``.

The probe is intentionally stdlib-only and never generates fixtures itself.
"""
import json
import sys
import tracemalloc
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import stereo_molecule_wire.__main__ as cli_entry  # noqa: E402


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if len(argv) != 2:
        print('usage: repair_mem_probe.py <bad.smw> <target>', file=sys.stderr)
        return 64
    bad_path, target_path = argv
    tracemalloc.start()
    try:
        exit_code = cli_entry.main(['repair', bad_path, '-o', target_path])
        _current, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    print(json.dumps({'peak_bytes': peak, 'exit_code': exit_code}, separators=(',', ':')))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
