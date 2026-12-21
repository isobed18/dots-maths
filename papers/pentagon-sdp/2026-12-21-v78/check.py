"""Rational inequalities for the order-free E32 two-B plus two-F support."""
from fractions import Fraction as F
a = F(293,500)
d, R, eps = 2-3*a, 2*a-1, F(122,125)
Q = 3+2*(1-3*a/2)**2/(2+a-3*a*a/2)
Q0 = F(1507,500)
W = (7-2*Q0)/(Q0-F(5,2))
assert (2-a)**2 < 2
assert 0 < d < a and Q > Q0 and 3*a < W < min(4*a,2)
cut = 3*a*a+(W-3*a)**2
assert cut < (2-eps)**2
self_bound = 2*a*a+(2*a)**2/(2*eps*(4-a-eps))
same_pair_floor = F(1,2)*(1-4*(a-d)**2/eps)
mixed_pair_floor = d*(2-a)-3*d*d/2-a**3/4-a*a/(2*eps)
assert self_bound < 1 and same_pair_floor > 0 and mixed_pair_floor > 0
assert 1-a-a*a/4 > 0 and (a*a+3*a-2)/(2*a) > 0
b = R*(2-a*a)/(1-a)-a*a/2
norm = 3*(a-d)**2 + a*a + (a+b)**2
assert b > 0 and norm < 2*eps
print('q178: Qmin',Q,'edge upper',W,'core squared gap',(2-eps)**2-cut)
print('self ceiling',self_bound,'same/genuine mixed pair floors',same_pair_floor,mixed_pair_floor)
print('synthetic debit',b,'wall margin',2*eps-norm)
