from fractions import Fraction as F
from itertools import product

a=F(293,500)
delta,width,R=2-3*a,4*a-2,2*a-1
p=1/a-F(3,2)
Q=3+2*(1-F(3,2)*a)**2/(2+a-F(3,2)*a*a)
Q0=F(1507,500)
assert 0<a<F(2,3) and 0<delta<a and 0<p<F(1,2)
assert Q>Q0
w=(7-2*Q0)/(Q0-F(5,2))
floor=F(47,50)
assert 0<w<2 and a*w<(2-floor)**2
assert 4*a*a/(2-a)<1
lower_BB=delta*(2-a)/2-a**3*(1/(2-a)-F(1,2))
lower_Bf=delta*(2-a)/2-a**3/(2*(2-a))
assert min(lower_BB,lower_Bf)>0

# Mark f-D when f is charged. The only possible synthetic row is C
# in the f column. The convex endpoint bound on r_f/q_C is 2R.
assert R/(F(1,2)-a/4)-a*a/2 < 2*R
charged_f=F(8,3)*width**2+4*a*a+(2*R)**2
assert charged_f < 2*floor

# Mark B-C when f is exact. Only D can carry B synthetic entries.
beta=R/p-a*delta/2
assert beta>0
k=F(3,2)
def row(L,H,l,h):
    out=[]
    for g in product([L,H],repeat=3):
        m=sum(g)/3
        out += [sum((v-m)**2 for v in g)+(m-k*c)**2/(F(1,3)+k*k)
                for c in [l,h]]
    return max(out)
A=row(delta,a,delta,a)
C=row(delta,a,F(0),F(0))
D=row(-beta,F(0),delta,a)
exact_f=3*A+C+D
assert exact_f == F(104976092912358597,56733875000000000)
assert exact_f < 2*floor
print('mass lower, edge upper, floor:',Q,w,floor)
print('genuine pairing floors:',lower_BB,lower_Bf)
print('charged f section margin:',2*floor-charged_f)
print('exact f row maxima:',A,C,D)
print('exact f section margin:',2*floor-exact_f)
