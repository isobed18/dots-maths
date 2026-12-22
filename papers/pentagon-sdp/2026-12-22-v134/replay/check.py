from pathlib import Path
from runpy import run_path
import sys
root=Path(__file__).resolve().parent
C=run_path(str(root/"twelve-parents.py"))["parents"]()
sys.argv=["check-bank-sharp.py"]
ns=run_path(str(root/"check-bank-sharp.py"),run_name="__main__")
assert all(tuple(g)==C[n-1] for n,(g,_,__) in ns["cases"].items())
print("PASS all seven marked support comparisons and canonical identities")
