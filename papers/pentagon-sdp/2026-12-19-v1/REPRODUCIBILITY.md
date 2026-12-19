# Proof components and exact reproduction

The two notes and PDF sources are in this release directory. All scripts use the Python 3 standard library; run them from `repro/` so helper scripts remain adjacent. File digests are in `SHA256SUMS`. Numbers below count finite computational charts, not a uniqueness or general rank classification.

| Proof component | Exact scripts |
| --- | --- |
| [Equitable quotient comparison](proofs/radial-c5-equitable-through13.md) | [Block-constant check](repro/c5-block-constant-through13-check.py) |
| [Single short pair and matching support](proofs/radial-c5-one-short-threshold.md) | [Long-only](repro/c5-long-only-through13.py), [one short](repro/c5-single-short-through13.py), [matching contrast](repro/c5-matching-contrast-through13.py) |
| [Singleton sources, Theorems A and B](proofs/c5-two-short-pairs-singleton-sources.md) | [Common-source mixed 120](repro/c5-common-singleton-mixed-through13.py), [other shared-source branches](repro/c5-shared-singleton-branches-through13.py), [distinct/common target 140](repro/c5-distinct-singletons-common-target-through13.py), [distinct adjacent targets 84](repro/c5-distinct-singletons-adjacent-targets-through13.py), [other distinct targets 50+50](repro/c5-distinct-singletons-other-target-orbits-through13.py) |
| [Mixed disjoint singleton case](proofs/c5-mixed-disjoint-singleton-addendum.md) | [36+36 boxes](repro/c5-mixed-disjoint-singleton-through13.py) |
| Remaining two-paid cases, Section 3 of the first preprint | [211 two-site star boxes](repro/c5-two-paid-nn-two-site-star.py), [215+84 mixed boxes](repro/c5-two-paid-sn-nn.py) |
| Remaining three-paid star cases, Sections 2–3 of the second preprint | [126 occupancies / 316 tetrahedra](repro/c5-three-paid-nn-three-site-star.py), [60 contrast bounds for target size at least four](repro/check-c5-three-mark-contrasts.py) |
| [Fourteen-site rational witness](proofs/fourteen-site-witness.md) | [Exact upper witness](repro/check-c5-14-ordinary.py) |

The first preprint's case split uses the above prior components and adds the remaining split cases. The second is scoped to a same-source star in a single nonsingleton–nonsingleton rectangle; it does not claim arbitrary three paid pairs.
