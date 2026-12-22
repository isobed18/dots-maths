from pathlib import Path
import runpy
root=Path(__file__).resolve().parent
C=runpy.run_path(str(root/"twelve-parents.py"))["parents"]()
for script in ("check-f0.py","check-Bfull-compact.py"):
 ns=runpy.run_path(str(root/script),run_name="__main__")
 assert tuple(ns["g"])==C[109]
print("PASS S110 B-full chamber and canonical identity")
