"""Exact projected negative-type screen on sign-cut endpoints, Q(sqrt(2))."""
from fractions import Fraction as F
import json, sys

a=(2,-1)
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def sub(x,y): return (x[0]-y[0],x[1]-y[1])
def mul(x,y): return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def norm(x): return x[0]**2-2*x[1]**2
def divide(x,y):
    z=mul(x,(y[0],-y[1])); q=norm(y)
    p0,r0=divmod(z[0],q);p1,r1=divmod(z[1],q)
    assert not r0 and not r1
    return p0,p1
def qdivide(x,y):
    z=mul(x,(y[0],-y[1]));q=norm(y)
    return F(z[0],q),F(z[1],q)
def sgn(x):
    m,n=x
    if m>=0 and n>=0: return int(bool(m or n))
    if m<=0 and n<=0: return -1
    return 1 if ((m*m>2*n*n)==(m>0)) else -1

def basis(H,sites):
    ix=sites[-1]
    return [[add((2+2*(u==v),0),mul(a,((H[u]>>v&1)-(H[u]>>ix&1)-(H[ix]>>v&1),0)))
             for v in sites[:-1]] for u in sites[:-1]]

def eliminated(M, last=False):
    n=len(M); prev=(1,0)
    for j in range(n-1):
        p=M[j][j]
        if sgn(p)<=0: return False
        for i in range(j+1,n):
            for k in range(i,n):
                u=divide(sub(mul(p,M[i][k]),mul(M[i][j],M[j][k])),prev)
                M[i][k]=M[k][i]=u
            # Row j retains the coefficients for backward substitution.
        prev=p
    return M if last else sgn(M[-1][-1])>0

def cut(g,s):
    allbits=(1<<len(g))-1
    return tuple(v&(allbits^s if s>>i&1 else s) for i,v in enumerate(g))

def sign_class(H, I):
    n=len(H); anchor=I[0]; base=next(i for i in range(n) if i!=anchor)
    order=[i for i in range(n) if i not in (anchor,base)]+[anchor,base]
    R=eliminated(basis(H,order),last=True)
    assert R and sgn(R[-1][-1])<=0
    y={anchor:(F(1),F(0))}
    for j in reversed(range(n-2)):
        z=(F(0),F(0))
        for k in range(j+1,n-1):
            z=sub(z,mul(R[j][k],y[order[k]]))
        y[order[j]]=qdivide(z,R[j][j])
    y[base]=sub((0,0),(sum(z[0] for z in y.values()),sum(z[1] for z in y.values())))
    return tuple(sgn(y[i]) for i in I),sgn(R[-1][-1])

def check(g):
    n=len(g); I=[i for i,x in enumerate(g) if x.bit_count()>=4]
    cuts={cut(g,s) for s in range(1<<(n-1))}
    bad=[H for H in sorted(cuts) if not eliminated(basis(H,list(range(n))))]
    if not bad: return {"kind":"CND","cut_count":len(cuts)}
    failures=[]; classes=set(); residuals=set()
    for H in bad:
        delbad=[i for i in I if not eliminated(basis(H,[j for j in range(n) if j!=i]))]
        if delbad: failures.append((H,delbad))
        else:
            cls,res=sign_class(H,I)
            classes.add(cls);residuals.add(res)
    kind="DELETION" if failures else "MULTISIGN" if len(classes)!=1 else "FIXED"
    return {"kind":kind,"cut_count":len(cuts),"bad_count":len(bad),"I":I,"classes":sorted(classes),
            "residuals":sorted(residuals),"failed_deletions":sorted({i for _,l in failures for i in l})}

if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as f: R=json.loads(f.read().splitlines()[-1])
    out=[]
    for i,g in enumerate(R,1):
        z=check(g);out.append(z)
        print(i,z,flush=True)
    with open(sys.argv[2],"w",encoding="utf8") as f: json.dump(out,f,sort_keys=True,indent=2)
