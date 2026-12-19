"use strict";
const G=[338,1541,2186,788,3081,1856,2209,1348,169,2090,178,596];
const V=G.map((_,i)=>i), U=[0,1,4,10], M=[852,854,1860,1861,1876,1877,1878];
const b=585787, F=[[2,7],[3,8],[5,9],[6,11]];
const c=[[85,85,85,85],[85,182428,85,182428],[182428,85,182428,85],[85,85,85,85]];
const pairs=[[0,1],[0,4],[1,10],[4,10]];
function ok(x){if(!x)throw Error('certificate failed')}
function cut(s){return G.map((g,i)=>g&((s>>i&1)?4095^s:s))}
function project(O,scale,w){
 const J=V.filter(i=>!O.includes(i)),k=J.pop();
 return J.map(i=>J.map(j=>BigInt(2*scale*(1+(i===j))+w(i,j)-w(i,k)-w(k,j))));
}
function pivots(A, positiveOnly=true){let z=1n, out=[];for(let i=0;i<A.length;i++){
 const p=A[i][i];out.push(p); if(p===0n||(positiveOnly&&p<0n))break;
 for(let j=i+1;j<A.length;j++)for(let k=j;k<A.length;k++){
  const n=p*A[j][k]-A[j][i]*A[i][k];ok(n%z===0n);A[j][k]=A[k][j]=n/z;
 }z=p;
}return out}
function pd(A){const p=pivots(A);return p.length===A.length&&p.every(x=>x>0n)}
function cutPD(H,O=[]){return pd(project(O,500,(i,j)=>293*(H[i]>>j&1)))}
const range=Array.from({length:2048},(_,i)=>i);
ok(JSON.stringify(range.filter(s=>!cutPD(cut(s))))===JSON.stringify(M));
const unstable=M.map(s=>V.filter(i=>!cutPD(cut(s),[i])));
ok(JSON.stringify(unstable)===JSON.stringify([[1,10],[1,10],[0,4],[0,4],[0,1,4,10],[0,4],[1,10]]));
const uniq=new Map();
let tests=0;
for(const s of range)if(!M.includes(s))for(const t of M){
 const H=cut(s).map((a,i)=>a&cut(t)[i]);uniq.set(H.join(','),H);tests++;
}
ok(tests===14287&&uniq.size===12098);
for(const H of uniq.values())ok(cutPD(H));
for(let k=0;k<M.length;k++){
 const s=M[k],H=cut(s);
 const D=U.filter(i=>M.some(t=>!cutPD(H.map((a,j)=>a&cut(t)[j]),[i])));
 ok(JSON.stringify(D)===JSON.stringify(unstable[k]));
 if(s===1876)ok(U.every(i=>U.some(j=>((G[i]^H[i])>>j&1))));
 else ok(D.length===2&&(G[D[0]]>>D[1]&1));
}
ok(b*b-4000000*b+2e12<0&&b<2e6);
for(let p=0;p<4;p++)for(let e=0;e<4;e++){
 const [i,j]=F[e];
 for(let k=0;k<M.length;k++){
  const H=cut(M[k]);
  const w=(u,v)=>(H[u]>>v&1)?(((u===i&&v===j)||(u===j&&v===i))?c[p][e]:b):0;
  for(const q of unstable[k])if(!pairs[p].includes(q))ok(pd(project([q],1000000,w)));
 }
}
const HF=cut(1860),w=(u,v)=>!(G[u]>>v&1)?0:F.slice(1).filter((_,i)=>i!==1).some(([i,j])=>(u===i&&v===j)||(v===i&&u===j))?380:(HF[u]>>v&1)?585:1;
const q=pivots(project([],1000,w),false);
ok(q.slice(0,10).every(x=>x>0n)&&q[10]===-117246352672877249939216472450000000n);
ok(2*(b-380000)>b-182428);
console.log("PASS Type 6 bipartite cut census, pair-budget certificates, and strictly non-CND full-support fixture",q[10].toString());
const P=[2,6,8,9], Q=[3,5,7,11], A=[10,0], B=[4,1];
const R=[10,4,3,2,1,6,5,8,7,11,0,9], S=[1,0,6,5,10,3,2,11,9,8,4,7];
for(const p of [R,S])for(const i of V)for(const j of V)ok((G[i]>>j&1)===(G[p[i]]>>p[j]&1));
for(const s of M){
 ok(P.every(i=>s>>i&1)&&Q.every(i=>!(s>>i&1)));
 ok([A,B].every(([i,j])=>!(!(s>>i&1)&&(s>>j&1))));
 for(const W of [A,B])ok(pd(project(W,500,(i,j)=>293*(cut(s)[i]>>j&1))));
}
const permute=(s,p)=>V.reduce((r,i)=>r|((s>>i&1)<<p[i]),0);
ok(JSON.stringify([1860,1861].map(s=>permute(s,S)))===JSON.stringify([852,854]));
ok(JSON.stringify([854,1878].map(s=>permute(s,S)))===JSON.stringify([1861,1877]));
const L=[2,9], H=[3,11], Y=[6,8], Z=[5,7];
const bank=(X,Y)=>X.flatMap(i=>Y.filter(j=>G[i]>>j&1).map(j=>Math.min(i,j)*16+Math.max(i,j)));
ok(bank(L,H).length===4&&bank(Y,Z).length===4&&bank(Y,H).length===2&&bank(Z,L).length===2);
function endpoints(n,total){
 let whole=Math.floor(total/586),part=total%586;
 let arr=Array.from({length:n},(_,i)=>i<whole?586:i===whole?part:0), seen=new Map();
 function rec(a,rest){if(rest.length===0){seen.set(a.join(','),a);return;}for(let i=0;i<rest.length;i++)rec([...a,rest[i]],rest.filter((_,j)=>j!==i));}
 rec([],arr);return [...seen.values()];
}
let allBoxTests=0;
function capSum(ms,O,E,total){
 for(const s of ms)for(const e of endpoints(E.length,total)){
  ok(E.every(k=>((s>>(k>>4))^(s>>(k&15)))&1));
  const M=new Map(E.map((k,i)=>[k,e[i]]));const Cs=cut(s);
  const idx=(i,j)=>Math.min(i,j)*16+Math.max(i,j);
  const w=(i,j)=>(Cs[i]>>j&1)?(M.get(idx(i,j))??586):0;
  ok(pd(project(O,1000,w)));allBoxTests++;
 }
}
const low=[852,854], late=[1861,1877];
capSum(low,[10],bank([4],H),650);
capSum(low,[10],bank(Y,Z),1700);
capSum(low,[10],bank(Y,Z),1746);
capSum(low,[10],bank(Y,H),764);
for(const ms of [low,late]){
 capSum(ms,[],bank(L,H),1884);capSum(ms,[],bank(Y,Z),1648);
}
capSum(low,[],bank(Y,H),716);capSum(late,[],bank(Z,L),716);
capSum(low,[],bank([4],H),641);capSum(late,[],bank([1],L),641);
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
class Rat{
 constructor(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.a=a/g;this.b=b/g;}
 add(y){return new Rat(this.a*y.b+y.a*this.b,this.b*y.b)}
 neg(){return new Rat(-this.a,this.b)}
 sub(y){return this.add(y.neg())}
 mul(y){return new Rat(this.a*y.a,this.b*y.b)}
 div(y){return new Rat(this.a*y.b,this.b*y.a)}
 gt(y){return this.sub(y).a>0n}
 toString(){return this.a+'/'+this.b}
}
const t=(x,y=1)=>new Rat(x,y), m=x=>t(x,1000), one=t(1), two=t(2), four=t(4), half=t(1,2);
const k=one.div(m(586)).sub(t(3,2)), l=k.add(half), Lp=l.add(t(13,40).mul(k));
const pure=four.mul(Lp).add(t(17,10).mul(two.mul(Lp).sub(one))).sub(four);
ok(pure.toString()==='2881/117200');
const r0=t(11,100);
function verifyBounds(q,g,h,kl,X){
 const lower=r=>two.mul(m(1172).sub(q).mul(kl)).add(q.sub(m(586)).sub(m(1172).sub(q).mul(m(293))).mul(X(r)));
 const rows=r=>{const vd=two.mul(l).add(r);return two.mul(vd).add(g.mul(vd.sub(one))).add(h.mul(two.mul(kl).sub(m(293).mul(X(r)))))};
 const dl=lower(one).sub(lower(t(0))),du=rows(one).sub(rows(t(0)));
 ok(t(0).gt(dl)&&du.gt(t(0)));
 const a=lower(r0).sub(r0),z=rows(r0).sub(four);
 ok(a.gt(t(0))&&z.gt(t(0)));return [a,z].map(x=>x.toString());
}
const same=verifyBounds(m(650),m(1746),m(764),k,r=>one.add(r.div(m(650))));
const K=k.mul(one.add(m(293).mul(m(238))));
const opp=verifyBounds(m(641),m(1648),m(716),K,r=>one.sub(m(55).mul(half.sub(r.div(two)))).sub(m(130).mul(k.add(r.div(two)))).add(r.div(m(641))).div(m(1063)));
console.log("PASS complete analytic case sums",allBoxTests,pure.toString(),same,opp);
