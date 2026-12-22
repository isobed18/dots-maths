# The terminal q34 omission of E32 at original capacity

22 December 2026 — release 88. [Preprint (PDF)](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Exact predecessor replay](check-bridge.py).

The q34 terminal omission (two B sites, or its reflection) of a minimal fixed-capacity trim satisfies ordinary Gram comparison. Marking each A contact of one charged omitted B site and excluding live-bridge omissions yields three witnesses. Either a genuine contrast repair works, two distinct witnesses contradict the mass order, or a common witness gives a PSD bipartite principal deletion. This leaves only terminal q10 in the full E32 comparison ledger. Nonterminal q34 is not asserted.

Replay `python3 -I -B -S check-bridge.py`, which exhausts the 96 surviving marked bridge charts with exact rational arithmetic, and verifies the final constants. The included v74 primitives are SHA-256 pinned. `sha256sum -c SHA256SUMS` verifies the package.
