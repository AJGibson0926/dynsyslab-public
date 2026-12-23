"""The generated index of the documentation is current and every link between documents resolves."""
import subprocess
import sys
from pathlib import Path


def test_index_and_links():
    tool = Path(__file__).resolve().parents[1] / "tools" / "maintenance" / "docs_index.py"
    result = subprocess.run([sys.executable, str(tool), "--check"], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
