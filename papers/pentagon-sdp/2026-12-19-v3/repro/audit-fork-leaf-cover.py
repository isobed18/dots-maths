"""Audit the pinned three-mark one-rectangle checker without editing it."""
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from itertools import combinations, product
import json
from operator import mul
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PIN = "46a7747769b23189f6f0f7c1ed4a246cf7f9969d7db764fe6a7b56ab5a4dd587"
HELPER = "10db62188deb04c55acdef468c7de4b5454c4aa8c3e85e2a38d238e1b2b6f623"
source = (Path(sys.argv[1]) if len(sys.argv) == 2 else
          HERE / "c5-three-paid-fork-size-two.recovered.py").resolve()
helper = source.with_name("c5-common-singleton-mixed-through13.py")
assert sha256(source.read_bytes()).hexdigest() == PIN
assert sha256(helper.read_bytes()).hexdigest() == HELPER

code = source.read_text()
hook = "count+=1;depth=max(depth,h)"
assert code.count(hook) == 2
a, b, c = code.split(hook)
code = (a + '_leaf("2x2", m, (b0,b1,c0,c1,d0,d1), h); ' + hook + b
        + '_leaf("2xq", m, (b0,b1,c0,c1,d0,d1), h); ' + hook + c)
leaves = {}
A = F(577, 985)
assert (2 - A) ** 2 < 2 and 0 < A < 1

def logleaf(scope, m, ends, depth):
    assert len(ends) == 6 and all(type(x) is F for x in ends)
    assert 0 <= depth <= (7 if scope == "2x2" else 12)
    pairs = tuple(zip(ends[::2], ends[1::2]))
    for axis, (lo, hi) in enumerate(pairs):
        assert 0 <= lo < hi <= A
        subdivisions = 2 ** ((depth + 2 - axis) // 3)
        assert hi - lo == A / subdivisions
        assert (lo * subdivisions / A).denominator == 1
    leaves.setdefault((scope, m), []).append(pairs)

sys.argv = [str(source)]
exec(compile(code, str(source), "exec"), {"__file__": str(source), "_leaf": logleaf})

# Enumerate independent of the loop in the checked verifier.
expected = {}
for k, q, p in product(range(1, 8), repeat=3):
    n = 4 + k + q + p
    if n <= 13 and q >= p:
        expected["2x2", (1, k, 0, q, p, 1, 1, 1)] = n
for k, j, q, p in product(range(1, 8), repeat=4):
    n = 4 + k + j + q + p
    if n <= 13:
        expected["2xq", (1, k, j, q, p, 1, 1, 1)] = n
assert set(expected) == set(leaves)

summary = {}
for key, boxes in leaves.items():
    n = expected[key]
    group = summary.setdefault((key[0], n), [0, 0])
    group[0] += 1
    group[1] += len(boxes)
    assert sum(reduce(mul, (hi - lo for lo, hi in cube), F(1)) for cube in boxes) == A**3
    for left, right in combinations(boxes, 2):
        assert any(hi <= rlo or rhi <= lo for (lo, hi), (rlo, rhi) in zip(left, right))
for scope, start, expected_counts in [
    ("2x2", 7, ([1,2,4,6,9,12,16], [1,2,4,8,9,17,31])),
    ("2xq", 8, ([1,4,10,20,35,56], [1,4,10,33,45,142])),
]:
    actual = tuple([summary[scope, n][i] for n in range(start, 14)] for i in (0, 1))
    assert actual == expected_counts, (scope, actual)
    print("INDEPENDENT COVER PASS", scope, "occupancies", actual[0], "closed leaves", actual[1])
assert len(expected) == 176 and sum(len(b) for b in leaves.values()) == 307
print("SOURCE SHA256", PIN)
print("HELPER SHA256", HELPER)
print("Census: 176 occupancies; 307 exact dyadic leaves; full volume and disjoint interiors.")

cover = [dict(scope=scope, occupancy=m, boxes=[[[str(a), str(b)] for a,b in cell] for cell in leaves[scope,m]]) for scope,m in sorted(leaves)]
(HERE / "leaf-cover.json").write_text(json.dumps(cover, indent=2) + "\n")
