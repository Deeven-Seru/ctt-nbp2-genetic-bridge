"""Backward-compatible entry point for the colocalization analysis.

The implementation now lives in :mod:`cttnbp2.coloc`; this wrapper simply
reproduces the published posterior table.
"""

from pathlib import Path
import sys

# Allow running directly from a source checkout without installation.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cttnbp2.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
