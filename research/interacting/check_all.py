"""Run the earlier torus checks and the new local calculations."""
from pathlib import Path
from difflib import unified_diff
import subprocess
import sys

root = Path(__file__).resolve().parent
subprocess.run([sys.executable, "-I", str(root.parent / "outer-twist" / "check_all.py")], check=True)
for name in ("geometry", "continuum", "diagonal", "strata", "nullcone", "triple"):
    script = root / name / "check.py"
    record, = script.parent.glob("check*.txt")
    expected = record.read_text(encoding="utf-8")
    output = subprocess.check_output([sys.executable, "-I", str(script)], text=True)
    if expected != output:
        print("".join(unified_diff(expected.splitlines(True), output.splitlines(True),
                                   fromfile=str(record), tofile="current output")))
        raise SystemExit(f"Output mismatch for {name}")
    print(f"{name}: passed and reproduced {record.name}")
