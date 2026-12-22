# Exact ordinary radial comparison replays

Companion to the [E11 proof](E11.md).

All cut decisions are in the integer or exact quadratic/rational number fields. In the replay directory, for each cut-dependent E11 script run `python3 -B CHECKER.py eleven-cut-screen.py`. The two E11 leverage/constants files and the E7 no-V checker take no argument. The E37 checker takes no argument but imports the exact same local cut module. The bounds are conditional on their analytic branch; no individual checker is a general non-domination witness.

| Asset | SHA-256 | Gate |
|---|---|---|
| [eleven-cut-screen.py](../replay/eleven-cut-screen.py) | `d799f0d419b06f288bbb597ad3707e65dca65c4c4fed1b9a5b3472b8dc9d19aa` | quadratic-field tangent arithmetic |
| [check-e11-broad-strip.py](../replay/check-e11-broad-strip.py) | `81b25357d888616f80633e6d78bb2b6157d35e8980d3c1844c41ea55999f8c0c` | strip: 5,120 deletion vertices + fourteen forced-contact endpoints |
| [check-e11-pair.py](../replay/check-e11-pair.py) | `09720aaa5a5c835e5143270bece2b126873b778d3653f1fcef7d2eb751cf8f7a` | 17 non-PD cuts, one descending orientation, ordered-pair gates |
| [check-e11-projections-and-forced.py](../replay/check-e11-projections-and-forced.py) | `2829d4502814b43f1cd6df5a097ed38051b165da492ac7786160972f70e686a9` | 4/1/2 deletion masks; 64 + 6 forced edge endpoints |
| [check-e11-high-order.py](../replay/check-e11-high-order.py) | `44ed8a38390e1ced11bdb3f778f3e04637a5225ab78015e45d8605ef997f0822` | three high b vertices remove descending mask |
| [check-e11-exactly-two.py](../replay/check-e11-exactly-two.py) | `59db318f36036c6b78cc14f8f2332da0104ad8f9a9a9598494a3aa3defa732ad` | 27 supports, 126 patterns, 22 and then eight survivors |
| [check-e11-forbidden-triples.py](../replay/check-e11-forbidden-triples.py) | `963d570fbef0a621bb6eec92195429b421d5dc84447d1384bf5a0f8b23fae553` | two forbidden triples; 28 + 36 endpoints and a rational contact bound |
| [check-e11-contact-constants.py](../replay/check-e11-contact-constants.py) | `e58f7ab841c9c4bc46c17720062b5d0b9ceb95c3a7684d596962273d15bcc9f8` | mass iteration, ratios, and capped-core SPD |
| [check-e11-high-leverage.py](../replay/check-e11-high-leverage.py) | `bdbb785f1a54ff6241da66f543eaee013ae4cfb498bda5369d938c91a268f341` | 15 exact low-sum cells and 18 high-sum vertices |
| [check-e37-sum-and-contact.py](../replay/check-e37-sum-and-contact.py) | `843a4df3aa2d24cbd04267fb394a8a88c2453b5f0b70588d16327c133c1ee537` | 1,024 positive hyperplanes; exceptional bins 48,16,24 |
| [check-e7-no-v.py](../replay/check-e7-no-v.py) | `ba389dd4d5f019cc277d7d78d8b76e2451818af1c1193775d5918d0120eb472c` | E7 no-V: 95 mask sets, 271 assignments, eight final types |

An independent replay used adjacent-difference bases and an explicit generic (9\times9) all-Fraction solve for the final leverage cells. In the lower-sum chamber the 15 accepted cells have multipliers (0,1,3/4,5/8) with counts (6,7,1,1) and depth at most ten. Upper-sum maximum is exactly `2274538635056116860434505151/1141088517920282093750000000`. Lower-sum bound is exactly `12391058183372100795314448870208673402823419812727754423361833/6195550179263926969017837076433403365927772786745640884600000`. Both are strictly below two. The textual float emitted by the installed checker is informational only. E37 got a separate rational outer-cap replay and E7 a separate mask-assignment replay and quotient proof audit. No path conclusion follows from these full-box ordinary results.
