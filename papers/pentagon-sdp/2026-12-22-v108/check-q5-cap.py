"""E10 q5: exact raw deletion tangent under a 51/10 contact-sum cap."""
from itertools import combinations
G=(242,773,1130,404,1545,773,773,1545,1130,242,404)
I=tuple(range(1,11))
B={1,5,6}; C={2,8}; D={3,10}
E=tuple((i,j) for i,j in combinations(I,2) if G[i]>>j&1)
def tangent(M):
 u=I[-1]
 return [[M[i][j]-M[i][u]-M[u][j]+M[u][u] for j in I[:-1]] for i in I[:-1]]
def pd(P):
 M=[r[:] for r in P]; old=1
 for i in range(len(M)):
  p=M[i][i]
  if p<=0:return False
  for j in range(i+1,len(M)):
   for k in range(j,len(M)):
    v,r=divmod(p*M[j][k]-M[j][i]*M[i][k],old)
    assert r==0
    M[j][k]=M[k][j]=v
  old=p
 return True
bad=[]; counts=[]
for m in range(0,1024,2):
 M=[[2000*(i==j) for j in range(11)] for i in range(11)]
 W=[]
 for i,j in E:
  if ((m>>i)^(m>>j))&1:
   M[i][j]=M[j][i]=586
   if (i in C and j in B|D) or (j in C and i in B|D):W.append((i,j))
 if pd(tangent(M)):continue
 bad.append(m)
 assert len(W)==10
 k,r=divmod(5100,586); cnt=0
 for S in combinations(W,k):
  for e in set(W)-set(S):
   for i,j in W:M[i][j]=M[j][i]=586 if (i,j) in S else r if (i,j)==e else 0
   assert pd(tangent(M)),(m,S,e)
   cnt+=1
 counts.append(cnt)
assert bad==[404,788,900,916] and counts==[90]*4
print("q5 A0 deletion:",512-len(bad),"unrestricted and",sum(counts),"clipped strict tangent forms")
