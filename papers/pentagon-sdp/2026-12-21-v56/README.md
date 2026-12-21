# B-supported repairs on two omitted-site families in E13

**21 December 2026 · release 56 · English preprint**

- [Manuscript PDF](manuscript.pdf) · [LaTeX source](manuscript.tex)
- [Singleton deletion checker](check-exact.py) · [Two-law transport checker](check-transport.py) · [Checksums](SHA256SUMS)

A law omitting all of B and D and charging a single B site gives PSD deletion at that site. A second, two-law comparison treats arbitrary nonempty B-only residual when all B and D are omitted or both F sites are omitted and A, C, D are filled. In the marked q513 branch the comparison covers 24 profiles of the first type and 39 of the second; these include 16 and 17 multi-B profiles, respectively. With previous results, all singleton-B first-witness profiles are covered. A charged D is not covered, and whole q513 and E13 remain open.

Both Python 3 checkers run standalone and use only exact arithmetic and the standard library. Invoke each with `python3 -I -B -S` and the corresponding filename. Pass the `first-mark.json` from the immutable [release 39 replay package](https://github.com/isobed18/dots-maths/tree/433fcc333df4318e9828b2ef81590de451bf05f8/papers/pentagon-sdp/2026-12-21-v39) as an optional argument to audit counts.

Author: İshak Bedir Yorgancı. Mathematical and computational assistance: OpenAI Codex.
