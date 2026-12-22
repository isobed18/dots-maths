'use strict';
const assert=require('node:assert/strict');
const I=Array.from({length:11},(_,i)=>i),G=[242,1797,234,788,1033,1797,1797,1797,234,234,242];
const E=I.flatMap(i=>I.filter(j=>j>i&&((G[i]>>j)&1)).map(j=>[i,j]));
const a=586,D0=242;
const pd=M=>{let P=I.slice(0,-1).map(i=>I.slice(0,-1).map(j=>BigInt(M[i][j]-M[i][10]-M[10][j]+M[10][10]))),d=1n;
for(let i=0;i<10;i++){const p=P[i][i];if(p<=0n)return false;
for(let j=i+1;j<10;j++)for(let k=j;k<10;k++){const zz=p*P[j][k]-P[j][i]*P[i][k];if(zz%d)throw Error();P[k][j]=P[j][k]=zz/d;}d=p;}return true;};
const floors=(i,j,q)=>(q>>i&1)&&!(q>>j&1)&&I.filter(k=>(G[i]>>k&1)&&!(q>>k&1)).length===4;
// alpha=293/500, s=86/293, kappa=121/586, theta=113/500.
const Q=(p,d=1)=>[BigInt(p),BigInt(d)];
const add=([n,d],[p,e])=>[n*e+p*d,d*e];
const neg=([n,d])=>[-n,d];
const sub=(x,y)=>add(x,neg(y));
const mul=([n,d],[p,e])=>[n*p,d*e];
const div=([n,d],[p,e])=>[n*e,d*p];
const lt=([n,d],[p,e])=>n*e<p*d;
const eq=(x,y)=>!lt(x,y)&&!lt(y,x);
const alpha=Q(293,500), s=sub(Q(2),div(Q(1),alpha));
const gap=sub(Q(1,2),s), theta=Q(113,500);
assert(lt(Q(0),gap)&&lt(theta,s));
const low=add(add(mul(Q(4),s),mul(mul(Q(8),theta),s)),mul(mul(Q(4),alpha),mul(s,s)));
const high=add(alpha,div(mul(Q(4),sub(s,theta)),gap));
assert(eq(low,Q(69832,36625))&&eq(high,Q(114581,60500)));
assert(lt(low,Q(191,100))&&lt(high,Q(191,100)));
const budget=1910;
for(const [q,L,R,nEdges,nRaw,nClip] of [
 [3,[10,2,8,9],[5,6,7,4],13,832,104276],
 [11,[10,2,8,9],[5,6,7,4],13,832,104276],
 [6,[0,10,8,9],[5,6,7,3],14,836,137688],
]){
 const budgeted=(i,j)=>(L.includes(i)&&R.includes(j))||(R.includes(i)&&L.includes(j));
 assert(E.filter(([i,j])=>budgeted(i,j)).length===nEdges);
 let tally=[0,0,0],bad=[];
 for(let m=0;m<1024;m++){let M=I.map(i=>I.map(j=>i===j?2000:0)),Gd=[];
 for(const [i,j] of E){const cs=(m>>i^m>>j)&1;
   if(cs&&budgeted(i,j))Gd.push([i,j]);
   M[i][j]=M[j][i]=cs?a:floors(i,j,q)||floors(j,i,q)?D0:0;
 }
 if(pd(M)){tally[0]++;continue;}
 let fail=0;
 function check(){tally[1]++;if(!pd(M)){fail++;tally[2]++;} }
 if(Gd.length*a<=budget){check();} else {
  for(const [i,j]of Gd)M[i][j]=M[j][i]=0;
  const n=Gd.length,k=Math.floor(budget/a),r=budget%a;
  function fill(idx,left){
   if(!left){if(!r)check();else for(const [i,j]of Gd){if(!M[i][j]){M[i][j]=M[j][i]=r;check();M[i][j]=M[j][i]=0;}}return;}
   for(let t=idx;t<=n-left;t++){const [i,j]=Gd[t];M[i][j]=M[j][i]=a;fill(t+1,left-1);M[i][j]=M[j][i]=0;}
  }
  fill(0,k);
 }
 if(fail)bad.push([m,fail]);
 }
 assert(JSON.stringify(tally)===JSON.stringify([nRaw,nClip,0]) && bad.length===0);
 console.log('q',q,'cap',budget,'unrestricted positive',tally[0],'clipped vertices',tally[1],'PASS');
}
