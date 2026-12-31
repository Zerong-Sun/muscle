"""Run in a separate process so sibling experiments can reuse module names."""

import subprocess
import sys
import unittest
from pathlib import Path


class OfflineReplay(unittest.TestCase):
    def test_v14_both_runs(self):
        subprocess.run(
            [sys.executable, "-B", str(Path(__file__).with_name("checks.py")), "-q"], check=True
        )


if __name__ == "__main__":
    unittest.main()
