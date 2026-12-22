from collections import Counter
from fractions import Fraction as F
from runpy import run_path
from sys import argv

q=run_path(argv[1])
g=(498,1541,490,532,1033,1541,1541,1541,1541,490,498)
L=(0,2,9,10)
B=(1,5,6,7,8)
D,E=3,4
edges={tuple(sorted((i,j))) for i in range(11) for j in range(11) if g[i]>>j&1}
want={tuple(sorted((i,j))) for i in L for j in B}
want|={(2,D),(D,9),(0,E),(E,10),(D,E)}
assert edges==want and len(edges)==25
assert all((g[i]>>j&1)==(g[j]>>i&1) for i in range(11) for j in range(11))
bad=Counter()
for s in range(1<<10):
    H=q['cut'](g,s)
    if q['eliminated'](q['basis'](H,list(range(11)))):
        continue
    i=sum(s>>j&1 for j in L)
    j=sum(s>>k&1 for k in B)
    assert i!=2 and (j not in (2,3) or i in (0,4))
    bad[i,j]+=1
assert bad=={(1,4):60,(0,3):40,(0,4):20,(3,1):20,(1,5):12,(0,5):4,(3,0):4}
assert sum(bad.values())==160
a=F(3,5)
D0=(2-a*a)**2-a*a
assert (2-a*F(9,4))*(2-a)>2*a*a
assert D0>0 and (2-3*a)/2-a**4/(2*D0)>0
assert (2-a)**2<2 and F(9,4)**2>5
print('PASS: E38 all 1024 exact cuts, 160 non-PD, no L 2:2, B 2:3 forces monochromatic L')
print('H and residual weights: exact strict moduli')
