"""Exact bounds for q50 with all residual ratios on the weak-core region."""
from fractions import Fraction as F
a,W,ep,s=F(293,500),F(49,25),F(193,200),F(283,200)
assert 3*a<W<4*a and s*s>2
assert (2-ep)**2-3*a*a-(W-3*a)**2==F(233,1000000)>0
assert 4-s*a-ep>0
b=2*a*a+(a*W)**2/(2*ep*(4-s*a-ep))
assert 1-b==F(17753987083,5321516625000)>0
print('all-ratio q50, W <=',W,'strict inverse self margin',1-b)
