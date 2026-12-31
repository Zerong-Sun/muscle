"""Subprocess isolation for sibling version imports."""

import subprocess
import sys
from pathlib import Path


def test_all():
    subprocess.run(
        [sys.executable, "-B", str(Path(__file__).with_name("verify35.py")), "-q"], check=True
    )
