# Appendix C: exact fifteen-label checks

These packets accompany [Appendix C](../../papers/odd-cycle-complements/appendix-c-fifteen-labels.md). The at-most-six-site case gives nonnegativity. The six listed seven-site occupations give strict positivity for one original block, simultaneously for every legal closer-cap tie. Unrestricted fifteen-label balanced splitting is not established.

Download the archives and [SHA256SUMS.txt](SHA256SUMS.txt). Run `sha256sum -c SHA256SUMS.txt` beside the downloads. Extract **each archive into its own empty directory** and run its commands there. First run `sha256sum -c MANIFEST.sha256` in each extracted directory. Use Python 3 (no dependencies), Bash, standard command-line utilities, and G++ with C++17, `__int128`, and UBSan. Do not set `PYTHONOPTIMIZE`.

| Case | Packet | Replay |
| --- | --- | --- |
| At most six sites | [Bounded-support checks](balanced-fifteen-label-six-support-b24.tar.gz) | See below |
| 2223222 | [Routing](m7-2223222-ptolemy-exact.tar.gz) | `python3 -B m7-2223222-ptolemy-check.py` |
| 2223222 | [Planar score](m7-directional-transfer-compression-exact.tar.gz) | `bash replay-directional.sh` |
| 2223132 | [Routing](m7-2223132-routing-exact.tar.gz) | `python3 -B check-routing.py` |
| 2223132 | [Planar score](m7-2223132-directional-exact.tar.gz) | `bash replay.sh` |
| 1222323 | [Routing](m7-1222323-routing-exact.tar.gz) | `python3 -B check-routing.py` |
| 1222323 | [Planar score](m7-1222323-directional-exact.tar.gz) | `bash replay-family.sh` |
| 1222332 and 1223322 | [Routing and planar score](m7-1222332-1223322-exact.tar.gz) | `bash replay-family.sh` |
| 1223232 | [Routing and planar score](m7-1223232-exact.tar.gz) | `bash replay.sh` |

For the bounded-support packet, run:

```sh
python3 -B replay-m7-sparse.py --ubsan > charts-up-to-five.log
python3 -B replay-m7-six-support.py --ubsan > charts-six.log
python3 -B compare-m7-receipts.py charts-up-to-five.log charts-six.log
```

A routing checker alone supplies an adjacent contraction, not a balanced-split proof. Read the corresponding planar score check as well.
