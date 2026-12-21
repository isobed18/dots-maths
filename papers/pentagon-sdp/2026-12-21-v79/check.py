from fractions import Fraction as F

a=F(293,500)
delta,width=2-3*a,4*a-2
Q0=F(1507,500)
Q=3+2*(1-F(3,2)*a)**2/(2+a-F(3,2)*a*a)
assert Q>Q0 and a<F(2,3)
w=(2+4*a)*(4-Q0)
floor=F(41,100)
assert a*w < (2-floor)**2
H=2-a*w/2
assert H>0
pair=delta*(2-a)/2-a**3*(1/H-F(1,2))
single=3*a*a/H+a*a*(F(1,2)+a*a/(4*H))
assert pair>0 and single<2

# Low-D-incidence branch: a marked F omission is impossible.
Fsign=delta*(2-a)/2-a**3/(2*H)
simple=F(8,3)*width*width
assert Fsign>0 and simple<2*floor

# High-D-incidence branch: every virtual B column has inverse energy <1.
W=w-2
h=2-a*W/2
D=2-2*a*a-3*a**3*W/(4*h)
g=a*a*W/(2*h)
assert W>0 and h>0 and D>0
def virtual(c):
    return 3*a*a/h+c*c/2+max(a*c/2,g-delta*c/2)**2/D
bounds=(virtual(delta),virtual(a))
assert max(bounds)<1
print('mass lower, edge upper, floor:',Q,w,floor)
print('B-pair lower, single-column upper:',pair,single)
print('excluded-F response margin, genuine-only margin:',Fsign,2*floor-simple)
print('virtual endpoint bounds:',*bounds)
