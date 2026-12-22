from itertools import combinations
from runpy import run_path
from collections import Counter
from sys import argv
q=run_path(argv[1])
g=(242,773,1162,788,1033,1537,1537,773,1162,234,372)
n=11
I=(1,2,7,8,9)
U=(0,3,10)
Ubits=sum(1<<i for i in U)
allbits=(1<<n)-1
P=[]
for s in range(1<<(n-1)):
    if not q['eliminated'](q['basis'](q['cut'](g,s),list(range(n)))):
        P.append(s if s>>1&1 else allbits^s)
def bits(a):
    return tuple(i for i in range(n) if a>>i&1)
eligible=(*I,*U)
Zs=[]
for size in range(2,len(eligible)+1):
    for Zi in combinations(eligible,size):
        Z=sum(1<<i for i in Zi)
        if any((g[i] & ~Z).bit_count()<4 for i in Zi):continue
        assert size<=4
        Rs=[]
        for R in range(1<<n):
            if not (R&Ubits) or (R&~Z):continue
            if size==2 and R!=Z:continue
            Rs.append(R)
        Zs.append((Z,Rs))
counts=Counter()
cases=[]
for L,Lrs in Zs:
    for H,Hrs in Zs:
        shared=L&H
        if shared.bit_count()>1 or shared&~Ubits:continue
        Lonly=L&~H; Honly=H&~L
        assert H!=L
        if (H>>3&1) and not (L>>3&1):continue # descending law fills all U
        cuts=[s for s in P if Lonly&s==Lonly and Honly&s==0]
        if not cuts: continue
        for R in Lrs:
            for S in Hrs:
                if R&S:continue
                forb=tuple(g[i]&S if R>>i&1 else g[i]&R if S>>i&1 else 0 for i in range(n))
                G=tuple(a&~b for a,b in zip(g,forb))
                if any((G[i]&~L).bit_count()<4 for i in bits(L)) or any((G[i]&~H).bit_count()<4 for i in bits(H)):continue
                ok=[]
                for s in cuts:
                    if q['eliminated'](q['basis'](q['cut'](G,s),[i for i in range(n) if not (shared>>i&1)])):continue
                    ok.append(s)
                if ok:
                    counts[(len(bits(R)),len(bits(S)))]+=1
                    cases.append((bits(L),bits(H),bits(R),bits(S),len(ok)))
print('census',len(Zs),len(cases),counts)


# If every non-PD sign cut of the i-deleted tangent has constant sign
# on J, a true-null law with only J omitted forces the principal PSD.
def base_bad(H,i):
    V=[j for j in range(n) if j!=i]
    return [s for s in range(1<<(n-1))
            if not q['eliminated'](q['basis'](q['cut'](H,s),V))]
from functools import lru_cache
@lru_cache(None)
def bad_at(i):
    return base_bad(g,i)
def closed(i,L):
    J=sum(1<<j for j in L if j!=i)
    return not any(s&J and (~s)&J for s in bad_at(i))
assert len(Zs)==27 and len(cases)==126
assert counts=={(1,1):54,(2,1):36,(1,2):33,(3,1):3}
fail=[]
for L,H,R,S,_ in cases:
    assert len(R)==1 or len(S)==1
    if ((len(R)==1 and closed(R[0],L)) or
        (len(S)==1 and closed(S[0],H))):
        continue
    assert len(set(L)&set(H))==1
    fail.append((L,H,R,S))
assert len(fail)==22
print('PASS: every two-zero E11 case with disjoint omissions closes by star')
print('Shared-omission survivors:', len(fail))
print('Residual type counts:', sorted(Counter((len(row[2]),len(row[3])) for row in fail).items()))

last=[]
for L,H,R,S in fail:
    if not {0,10}&set(R) or not {0,10}&set(S):continue
    shared,=set(L)&set(H)
    if shared==3 or 3 in H:continue
    if shared==10:
        if not (10 in R and 10 not in S and 0 in S):continue
    if shared==0:
        if not (0 in S and 0 not in R and 10 in R):continue
    if shared==0: assert L==(0,3,10)
    if shared==10: assert H==(0,9,10)
    last.append((L,H,R,S))
assert len(last)==8
print('PASS: eight high shared cases require one of the two forbidden triples')
