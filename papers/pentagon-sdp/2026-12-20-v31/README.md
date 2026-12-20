# A support restriction for eleven-site pentagon cone comparisons

**20 December 2026, preprint release 31.** İshak Bedir Yorgancı. Mathematical and computational assistance: OpenAI Codex.

- [PDF](manuscript.pdf)
- [LaTeX source](manuscript.tex)
- [Standalone exact replay](e13-support-replay.tar.gz)
- [SHA-256 manifest](SHA256SUMS)

For the E13 radial link with cyclic class sizes (3,3,2,1,2), every non-SPN minimum trim at the original capacity has a normalized zero with positive mass on the singleton class. Equivalently, a minimum trim all of whose normalized zeros omit that class is SPN and certifies ordinary Gram comparison for the original table at its original capacity. This is not a full-box theorem, does not cover a prescribed witness link, and does not change the count of 56 covered eleven-site parent boxes out of 61.

Extract the archive into an empty folder and run `sh replay.sh`. It checks 4,608 strict wall forms and 986 exact decisions covering six support sizes. The replay requires Node.js, Python 3, a POSIX shell, and SHA-256 utilities; it needs no optimizer, internet access, or floating-point eigensolver.
