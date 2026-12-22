"""Independent E15 q1025/q1029 residual finish del-A0 cut vertices."""
from fractions import Fraction as F
from itertools import combinations
a=F(293,500); t=5*a-2
assert 2*a*a<1 and t<2
assert 2/a-a/2-1-(t+a)/(2-t)==F(22044357,31351000)>0
assert 2+12*a-4/a<F(221,100)
S=(1,2,3,4,5,6,7,8,9,10);B=(1,5,6,7);C=(2,8,9)
T=[(b,c)for b in B[1:]for c in C]
def detpd(P):
    scale=1
    for k in range(len(P)):
        p=P[k][k];assert p>0
        for i in range(k+1,len(P)):
            for j in range(i,len(P)):
                r,d=divmod(p*P[i][j]-P[i][k]*P[k][j],scale)
                assert d==0
                P[i][j]=P[j][i]=r
        scale=p
ct=0
for f in (False,True):
    common=[(10,j,586)for j in B]+[(3,j,586)for j in C]+[(1,j,586)for j in C]+[(4,10 if f else 3,586)]
    for k in range(4):
        for full in combinations(T,k):
            extra=[None] if k<3 else [None]+[j for j in T if j not in full]
            for chosen in extra:
                P={i:{j:2000*(i==j)for j in S}for i in S}
                vals=common+[(i,j,586)for i,j in full]
                if chosen is not None:vals.append((*chosen,452))
                for i,j,w in vals:P[i][j]=P[j][i]=w
                J=tuple(i for i in S if i!=4)
                detpd([[P[i][j]-P[i][4]-P[4][j]+P[4][4]for j in J]for i in J])
                ct+=1
assert ct==1268
print('PASS',ct,'exact endpoint forms and shared-A scalar gap')
