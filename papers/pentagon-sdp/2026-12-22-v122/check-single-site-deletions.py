#!/usr/bin/env python3
"""All six single-site deletion orbits of the fixed v12 13-site obstruction."""
import hashlib
from pathlib import Path
import runpy
import sys
from fractions import Fraction as F

pin=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("release12-check.py")
assert hashlib.sha256(pin.read_bytes()).hexdigest()=="ed165edf5e41b78914f505e9aedb8a178ff0489de47ee3a09e7280fb5981e7a9"
v=runpy.run_path(str(pin))
lam0=F(478,1681)
assert v["lam"]==lam0
names=v["names"]; sizes=v["sizes"]; assert sizes==(3,3,1,1,1,4)
beta=F(25,239); j0=F(675,478)
left=(j0,F(3,2),F(1,2),beta,0,0)
right=(j0,0,0,0,beta,2)
# Drop an incident indispensable pair, using the verified v12 full comparator.
# The same-capacity minimizing law must avoid the removed site.
deck={1:((0,1),right),2:((0,2),right),3:((2,3),right),
      4:((0,4),left),5:((4,5),left)}
for site,(pair,law) in deck.items():
    O=names.index(site)
    assert site in pair and pair in v["repaired"] and law[site]==0
    q=[F(law[g],sizes[g])for g in names]
    assert sum(q)==1/lam0 and q[O]==0
    assert sum(v["M"](i,j)*q[i]*q[j]for i in range(13)for j in range(13))==1/lam0
    print("same-capacity deletion",site,"via",pair,"lambda",lam0)

# Drop the first J vertex. Preserve the new minimizer's J+B+Q support.
keep=tuple(range(1,13))
x=F(14,25); w=F(29289,50000); z=F(448711,956000)
j=F(900,1054); t=F(275,1054); lam=F(1054,3283)
c=F(3,10); b=(1-c*t)/2; f=(1-x*j-2*c)/t
assert b==F(1943,4216) and f==F(-412,1375)
def edit(i,k):
    if i==k:return F(2)
    g,h=sorted((names[i],names[k]))
    if g in (1,2) and h==5:return b
    if g in (1,2) and h==4 or (g,h)==(3,5):return c
    if (g,h)==(3,4):return f
    return v["M"](i,k)
M=[[edit(i,k) for k in keep]for i in keep]
q=[j/2 if names[i]==0 else F(1,2) if names[i]==5 else t if names[i]==4 else F(0)for i in keep]
assert sum(q)==1/lam and all(sum(e*u for e,u in zip(row,q))==1 for row in M)
assert all(M[i][j]<=v["M"](k,l) and (q[i]*q[j]==0 or M[i][j]==v["M"](k,l))
           for i,k in enumerate(keep)for j,l in enumerate(keep))
assert all(M[i][i]==2 for i in range(12))
assert len(v["psd"](M))==12
assert len(v["psd"]([[e-lam for e in row]for row in M]))==12
print("J deletion at own capacity",lam,"PQ",f)
print("all six site-deletion orbits passed")
