"""Complete S17, S41 and S103 release replay, including canonical parent identities."""
from pathlib import Path
from runpy import run_path
root=Path(__file__).resolve().parent
s17=run_path(str(root/'s17/check-s17.py'))
s41=run_path(str(root/'s41/check-s41.py'))
s103=run_path(str(root/'s103/check-s103.py'))
assert list(s17['canonical'][16])==s17['g']
assert list(s17['canonical'][40])==s41['g']
assert list(s17['canonical'][102])==s103['g']
print("PASS canonical S17, S41 and S103; 63/147 complete parent boxes cumulatively")
