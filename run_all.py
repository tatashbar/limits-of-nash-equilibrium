"""Run from any directory with python3 -B run_all.py. No network is used."""
from pathlib import Path
import subprocess
import sys

if sys.version_info < (3,10) or not __debug__:
    raise RuntimeError("Use Python 3.10+ without -O")
root=Path(__file__).resolve().parent
for path in ("thresholds.py","check_reductions.py","check_mixed.py","check_anchors.py","check_contact.py","check_twothree.py","check_fixed.py","check.py","binary_frontier.py","check_revision.py","check_binarysignals.py","frontier.py","check_global.py","check_joint.py","check_repair.py","check_unanimity.py","lab/check_lab.py"):
    script=root/"code"/path
    print("Running",path,flush=True)
    subprocess.run([sys.executable,"-B",script.name],cwd=script.parent,check=True)
print("All checks passed.")
