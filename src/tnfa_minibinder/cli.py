"""Run scripts/run_pipeline.py from the console entry point."""

from __future__ import annotations

import runpy
import sys
from pathlib import Path


def main() -> int:
    script = Path(__file__).resolve().parents[2] / "scripts" / "run_pipeline.py"
    if not script.exists():
        print(
            "scripts/run_pipeline.py not found; run from a source checkout.",
            file=sys.stderr,
        )
        return 1
    runpy.run_path(str(script), run_name="__main__")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
