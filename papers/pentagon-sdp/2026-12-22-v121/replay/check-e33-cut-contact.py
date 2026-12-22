from fractions import Fraction as F
import importlib
z=importlib.import_module("eleven-cut-screen")
G=(498,1541,106,916,1033,1541,1541,1033,1033,106,498)
I=list(range(11));A=(0,10);B=(1,5,6);C=(2,9);d=3;E=(4,7,8)
rep=[0]*11
for V,W in ((A,B),(B,C),(C,[d]),([d],E),(E,A)):
 for i in V:
  for j in W:rep[i]|=1<<j;rep[j]|=1<<i
assert tuple(rep)==G
bad=0
for s in range(1024):
 H=z.cut(G,s)
 if z.eliminated(z.basis(H,I)):continue
 bad+=1
 for i in A:assert z.eliminated(z.basis(H,[j for j in I if i!=j]))
 assert not(s&1) and sum(s>>j&1 for j in B)>=2
assert bad==39
a=F(293,500);q=a*a;L=2-5*q/2;c=3*q/2;b=2-3*a
assert L>0 and b>0
assert b-q*c/L==F(12420525097,142688750000)>0
assert L-q*c/b==F(12420525097,30250000000)>0
assert q-c*(2-q)/b==-F(96275618597,30250000000)<0
print("PASS E33: 39 bad cuts, both A deletions stable, strict A/B sign conditions and three rational contact slacks")
