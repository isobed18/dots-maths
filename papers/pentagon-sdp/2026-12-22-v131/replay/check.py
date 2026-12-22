from pathlib import Path
import runpy
root=Path(__file__).resolve().parent
for p in ("s71/check-s71.py","s88/check-s88.py","s102/check-s102-compact.py"):
    ns=runpy.run_path(str(root/p), run_name="__main__")
    if p.startswith("s102"):
        census=runpy.run_path(str(root/"s71/twelve-parents.py"))["parents"]()
        assert tuple(ns["g"])==census[101]
print("PASS S71, S88, S102 exact replay")
