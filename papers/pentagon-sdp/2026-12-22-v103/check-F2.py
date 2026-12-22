from fractions import Fraction as F
from itertools import combinations, product
from runpy import run_path
from pathlib import Path
from hashlib import sha256
path=Path(__file__).with_name('check-order.py')
assert sha256(path.read_bytes()).hexdigest()=='7667e7cba6b2ec122908afe05b0710633825170ad2b2e3ec2f031b1e6141d298'
z=run_path(str(path)); A,B,C,D,H,E,G,full,bs,mat,cut,pd,orient=(z[k]for k in('A','B','C','D','F','E','G','full','bs','mat','cut','pd','orient'))
q=276
def orb(o):
 a,b,c,d,f=((o&g).bit_count()for g in(A,B,C,D,H));return min((a,b,c,d,f),(c,b,a,f,d))
dead={orb(o)for o in(34,98,106,146,178,242,404,773)}
v=orient();forms=v[3]+v[-1]+[full^m for m in v[-1]]
out=[]; n=p=0
for x in range(full+1):
 if not 2<=x.bit_count()<=5 or orb(x)in dead or x&B or (x&~4).bit_count()<2:continue
 if any((G[i]&~x).bit_count()<4 for i in bs(x)):continue
 for m in forms:
  if (x&~q)&~m or q&m or not(m&G[2]):continue
  n+=1;J=bs(full^(x&q));M=mat(m,x,q)
  if pd(cut(M,J)):p+=1;continue
  out.append((x,m))
assert (n,p,len(out))==(287,195,92)
assert sorted((x,m)for x,m in out if x&H)==[(144,226),(144,234),(144,1250),(144,1258)]
assert all(not x&(B|C|H)for x,m in out if x!=144)
def pivot(T):
 T=[list(map(F,r))for r in T];p=[]
 for i in range(len(T)):
  f=T[i][i];assert f>0;p.append(f)
  for j in range(i+1,len(T)):
   for k in range(i+1,len(T)):T[j][k]-=T[j][i]*T[i][k]/f
 return min(p)
rec=[]
for m in (226,234,1250,1258):
 M=mat(m,144,q);J=bs(full^(144&q));J=J[1:]+J[:1]
 ee=[(i,j)for i,j in E if (m>>i^m>>j)&1 and ((A>>i&1 and B>>j&1)or(B>>i&1 and A>>j&1))]
 assert len(ee)==6
 for i,j in ee:M[i][j]=M[j][i]=0
 for Y in combinations(ee,3):
  for i,j in Y:M[i][j]=M[j][i]=293
  for i,j in set(ee)-set(Y):
   M[i][j]=M[j][i]=121;rec.append(pivot(cut(M,J)));M[i][j]=M[j][i]=0
  for i,j in Y:M[i][j]=M[j][i]=0
assert len(rec)==240 and min(rec)==F(20432389045214000,304224092313607)
a=F(293,500);b=F(707,1000);T=F(19,10)
g=lambda t:t*(1-min(F(t),a)/2-(b-F(1,2))*max(F(0),t-a))
assert 1-a>0 and 1-a/2-3*(b-F(1,2))*a>0 and 6*a*a<4 and b*b<F(1,2)
v=min(sum(map(g,(T-y-w,y,w)))for y,w in product((F(0),a,2*a),repeat=2)if 0<=T-y-w<=2*a)
assert v-4*(1-b)==F(966903,125000000)>0
print('q276 exact',n,p,len(out),'clipped',len(rec),'minimum pivot',min(rec),'AB gap',v-4*(1-b))
