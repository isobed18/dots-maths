from pathlib import Path
from runpy import run_path
root=Path(__file__).resolve().parent
run_path(str(root/"check-s80.py"),run_name="__main__")
run_path(str(root/"check-transport-correlation.py"),run_name="__main__")
