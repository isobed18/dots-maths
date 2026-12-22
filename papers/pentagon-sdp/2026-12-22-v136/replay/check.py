from pathlib import Path
import subprocess,sys
from runpy import run_path
r=Path(__file__).resolve().parent
run_path(str(r/"check-bipartite-five-six-mixed.py"),run_name="__main__")
subprocess.run([sys.executable,"-I","-B","-S",str(r/"check-k66-all45.py")],check=True)
print("PASS all mixed K6,6 chambers")
