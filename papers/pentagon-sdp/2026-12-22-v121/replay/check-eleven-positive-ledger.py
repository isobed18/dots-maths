"""Recompute finite certificates for the ordinary-positive ledger."""
import importlib,json
z=importlib.import_module("eleven-cut-screen")
G=json.loads(open("eleven-parent-census.out").read().splitlines()[-1])
T=json.load(open("eleven-cut-screen.json"))
assert len(G)==len(T)==56
cnd={i for i,t in enumerate(T,1) if t["kind"]=="CND"}
stable={i for i,t in enumerate(T,1) if t["kind"]!="CND" and not t["failed_deletions"]}
sing={i for i,t in enumerate(T,1) if len(t.get("failed_deletions",[]))==1 and len(t["I"])>=2}
assert cnd=={1,17,18,19,20,23,24,41,46,47,53,54,55,56}
assert stable=={2,5,6,21,27,29,40,43,44,45,52}
assert sing=={8,22,28,31,42,49,50,51}
g=G[47]
assert g==[1010,1029,234,788,1033,1029,1029,1029,1033,1033,1010]
assert T[47]["failed_deletions"]==[2,3] and g[3].bit_count()==4 and g[2]>>3&1
I=list(range(11))
g=tuple(G[33])
assert g==(498,1541,106,1940,9,1541,1541,9,9,106,106)
p,q=0,3
X=(1,5,6);Y=(2,9,10);L=(4,7,8)
G0=[0]*11
for A,B in (([p],X),(X,Y),(Y,[q]),([q],L),(L,[p])):
    for i in A:
        for j in B:G0[i]|=1<<j;G0[j]|=1<<i
assert tuple(G0)==g
bad=[]
for s in range(1024):
    C=z.cut(g,s)
    if z.eliminated(z.basis(C,I)):continue
    bad.append(s)
    for i in (*X,*Y):assert z.eliminated(z.basis(C,[k for k in I if k!=i]))
    assert z.sign_class(C,list(X+Y))[0]==(1,1,1,-1,-1,-1)
assert len(bad)==24
closed=cnd|stable|sing|{30,34,48}
assert len(closed)==36
print("PASS: E34 regular deletions and sign class, 24 nonpositive cuts; E48 coupled omissions and separate E30 cuts; 36 of 56 nonbipartite")
print("Outside this generic-plus-two-special subledger:", sorted(set(range(1,57))-closed))
