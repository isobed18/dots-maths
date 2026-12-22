"""E16 q1797: actual zero or singleton exterior residual, raw Z Schur."""
from fractions import Fraction as F
a=F(293,500)
lo=(4*a-6*a*a)/2-a*a*a/(4-a*a)
assert lo>0 and a<2
print("strict raw offdiagonal inverse-pair lower",lo)
