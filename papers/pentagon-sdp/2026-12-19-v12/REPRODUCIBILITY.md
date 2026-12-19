# Reproduction

Run `python3 -B check.py`. No external dependencies. The checker uses exact rational arithmetic to validate the six-group capacity, both rank-three supported certificates, the explicit two short-orbit repairs, and all twelve fine deletion orbits. The rational row data in the checker are the compressed comparison certificates, not solver outputs to be trusted: every reconstructed fine matrix is tested by exact semidefinite LDL and all retained bounds checked directly.

Run `sha256sum -c SHA256SUMS` to verify the dated bytes. The PDF uses XeLaTeX and Latin Modern; timestamps and PDF IDs may differ on rebuild.
