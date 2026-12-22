from fractions import Fraction as F
a=F(293,500);p=1/a-F(3,2);d=4*a-2
g=2-2*a*a;c=a*a/(4*g);ell=F(1,2)+c
vm=a/2+3*a**3/(4*g);WC=(2+3*a)*(4-2/a)
def cert(box):
 (u,U),(t,T),(v,V)=box
 t=max(t,2-a-(4-a*a)*U)
 T=min(T,(1-2*u)/p)
 V=min(V,2*(U-p)/p)
 if t>T or v>V or t+v>WC:return None
 z=min(T+V,WC);k=z//a;J=k*a*a+(z-k*a)**2
 S=2-(F(1,2)+3*c)*J
 assert S>0
 tau=(2*a-1)/u-a*t/2-a*(F(1,2)+p-U)*v/(2*U)
 if tau<0:return None
 s=T/2+c*z
 return 2*d*d/g+2*d*d*J/(g*g*S)+(a*a+tau*tau)*ell+(3*a*a+(2*a*tau+tau*tau*vm)*s)/S
B=((p,F(1,2)),(F(0),3*a),(F(0),WC))
stack=[(B,0)];cnt=[0,0,0];D=0;mx=0
while stack:
 b,k=stack.pop();D=max(D,k)
 s=cert(b)
 if s is None:cnt[0]+=1;continue
 if s<F(197,100):cnt[1]+=1;mx=max(mx,s);continue
 assert k<30,(b,s)
 i=max(range(3),key=lambda i:(b[i][1]-b[i][0])/(B[i][1]-B[i][0]))
 lo,hi=b[i];m=(lo+hi)/2
 for y in ((lo,m),(m,hi)):
  z=list(b);z[i]=y;stack.append((z,k+1))
 cnt[2]+=1
print(cnt,D,mx)
assert mx<2
