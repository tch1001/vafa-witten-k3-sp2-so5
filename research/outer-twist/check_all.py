"""Reproduce the six calculations and verify all recorded output."""
from difflib import unified_diff
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
for name in ("oscillators", "microscopic", "global", "flux", "poles", "rank"):
    script = root / name / "check.py"
    record = script.with_name("check.txt" if name == "microscopic" else "checks.txt")
    expected = record.read_text(encoding="utf-8")
    output = subprocess.check_output([sys.executable, "-I", str(script)], text=True)
    if output != expected:
        print("".join(unified_diff(expected.splitlines(True), output.splitlines(True),
                                   fromfile=str(record), tofile="current output")))
        raise SystemExit(f"Output mismatch for {name}")
    print(f"{name}: passed and reproduced {record.name}")
