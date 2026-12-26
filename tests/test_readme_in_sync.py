"""Ensure README.md generated tables remain strictly synchronized with shipped CSV/JSON data."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_readme_tables_in_sync():
    script = REPO_ROOT / "scripts" / "make_readme_tables.py"
    proc = subprocess.run(
        [sys.executable, str(script), "--check"],
        capture_output=True,
        text=True,
        cwd=str(REPO_ROOT),
    )
    assert proc.returncode == 0, f"README drift detected:\n{proc.stderr}\n{proc.stdout}"
