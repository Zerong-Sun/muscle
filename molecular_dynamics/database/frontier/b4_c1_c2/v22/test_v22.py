"""Isolated invocation so older research scripts can reuse their local imports."""

import subprocess
import sys
from pathlib import Path


def test_development_and_control_archives():
    subprocess.run(
        [sys.executable, "-B", str(Path(__file__).with_name("verify22.py")), "-q"], check=True
    )
