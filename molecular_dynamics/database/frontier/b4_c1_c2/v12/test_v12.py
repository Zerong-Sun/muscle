"""Run the matched audit in a clean process to isolate experiment module names."""
import subprocess
import sys
import unittest
from pathlib import Path


class GuardedArchive(unittest.TestCase):
    def test_clean_replay(self):
        subprocess.run(
            [sys.executable, "-B", str(Path(__file__).with_name("checks.py")), "-q"],
            check=True,
        )


if __name__ == "__main__":
    unittest.main()
