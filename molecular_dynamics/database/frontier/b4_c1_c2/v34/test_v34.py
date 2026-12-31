"""Isolated replay of all archived integer evidence, without requiring a solver."""

import subprocess
import sys
from pathlib import Path


def test_offline_certificates():
    subprocess.run(
        [sys.executable, "-B", str(Path(__file__).with_name("verify34.py")), "-q"], check=True
    )
