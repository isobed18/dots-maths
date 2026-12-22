from fractions import Fraction as F
from importlib import import_module
z=import_module("eleven-cut-screen")
g=(498,517,1258,788,1033,517,517,517,1033,1258,788)
p=0;B=(1,5,6,7);C=(2,9);D=(3,10);E=(4,8)
gg=[0]*11
for l,r in (([p],B),(B,C),(C,D),(D,E),(E,[p])):
 for i in l:
  for j in r:gg[i]|=1<<j;gg[j]|=1<<i
assert tuple(gg)==g
bad=[]
for mask in range(1024):
 H=z.cut(g,mask)
 if z.eliminated(z.basis(H,list(range(11)))):continue
 bad.append(mask)
 assert all(z.eliminated(z.basis(H,[i for i in range(11) if i!=j])) for j in C)
 bits=lambda i:(mask>>i)&1
 assert bits(C[0])==bits(C[1])
 if bits(p)!=bits(C[0]):assert all(bits(i)==bits(p) for i in D)
assert bad==[226,234,242,250,482,490,498,506,517,525,533,535,541,565,597,661,773,775,781,788,789,790,791,797,805,820,821,837,852,853,901,916,917]
assert F(376,266)**2<2
assert z.sgn((68,-48))>0 # 12(2-sqrt(2))^2 - 4
assert z.sgn((-376,266))>0 # 4 - 19(2-sqrt(2))^3
print("PASS E30: 33 bad cuts, common C signs and conditional D signs; active-core norm <2")
