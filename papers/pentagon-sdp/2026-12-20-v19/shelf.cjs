const fs=require('node:fs');
const graph=[242,773,1162,788,1033,1793,1793,773,234,234,116],n=11,sc=1000000;
const I=Array.from({length:n},(_,i)=>i), N=graph.map(mask=>I.filter(i=>mask>>i&1)), E=I.flatMap(i=>N[i].filter(j=>j>i).map(j=>[i,j]));
const en=N.map((ns,i)=>ns.map(j=>[j,E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))]));
const defaultW=[E.map(()=>0),E.map(([i,j])=>i===2&&j===7?250000:586000)];
const ALL=2047, idx=Array.from({length:n},()=>Array(n).fill(-1));
E.forEach(([i,j],k)=>idx[i][j]=idx[j][i]=k);
const lawCount=Object.create(null);
function ldl(Mat){let M=Mat.map(r=>r.slice()),p=1n;for(let j=0;j<M.length;j++){let d=M[j][j];if(d<=0n)return [false,j,String(d)];for(let r=j+1;r<M.length;r++)for(let c=r;c<M.length;c++){let u=(M[r][c]*d-M[r][j]*M[c][j]);if(u%p!==0n)throw Error('bareiss');M[c][r]=M[r][c]=u/p;}p=d;}return [true];}
function sweep(W,X,O,R=O){let [L,U]=W,[l,u]=X,change=0;
  for(let i=0;i<n;i++){
    const p=en[i].map(([j,e])=>Math.floor(L[e]*l[j]/sc)), q=en[i].map(([j,e])=>Math.ceil(U[e]*u[j]/sc));
    const sumP=p.reduce((x,v)=>x+v,0),sumQ=q.reduce((x,v)=>x+v,0);
    if(sumQ+2*u[i]<sc||(!(R>>i&1)&&sumP+2*l[i]>sc))return -1;
    if(!(R>>i&1)){let lo=Math.max(l[i], Math.floor((sc-sumQ)/2)), hi=Math.min(u[i],Math.ceil((sc-sumP)/2));if(lo>hi)return -1;change+=lo-l[i]+u[i]-hi;l[i]=lo;u[i]=hi;}
    for(let h=0;h<en[i].length;h++){let [j,e]=en[i][h],loE=L[e],hiE=U[e],loM=l[j],hiM=u[j];
       let d=sc-(sumQ-q[h])-2*u[i], b=sc-(sumP-p[h])-2*l[i];
       if(d>0){if(!hiE||!hiM)return -1;loE=Math.max(loE,Math.floor(d*sc/hiM));loM=Math.max(loM,Math.floor(d*sc/hiE));}
       if(!(R>>i&1)){if(b<0)return -1;if(loM)hiE=Math.min(hiE,Math.ceil(b*sc/loM));if(loE)hiM=Math.min(hiM,Math.ceil(b*sc/loE));}
       if(loE>hiE||loM>hiM)return -1;change+=loE-L[e]+U[e]-hiE+loM-l[j]+u[j]-hiM;L[e]=loE;U[e]=hiE;l[j]=loM;u[j]=hiM;
    }
  }
return change;}
function both(W,X,Y,O,P,s,nitr=8,R=O,S=P){for(let r=0;r<nitr;r++){let d1=sweep(W,X,O,R);if(d1<0)return false;let d2=sweep(W,Y,P,S);if(d2<0)return false;
  for(let i=0;i<n;i++){let [a,b]=(s>>i&1)?[X,Y]:[Y,X]; if(a[0][i]>b[1][i])return false;a[1][i]=Math.min(a[1][i],b[1][i]);b[0][i]=Math.max(b[0][i],a[0][i]);}
  for(let [a,b] of [[X,Y],[Y,X]]){let al=a[0].reduce((x,v)=>x+v,0),bu=b[1].reduce((x,v)=>x+v,0);if(al>bu)return false;for(let i=0;i<n;i++){a[1][i]=Math.min(a[1][i],bu-al+a[0][i]);b[0][i]=Math.max(b[0][i],al-bu+b[1][i]);}}
  if(!contrast(W,X,Y,R,S,s))return false; if(!d1&&!d2&&r>4)break;
}return true;}
function contrast(W,X,Y,R,S,t){let [L,U]=W, DS=Array.from({length:n},(_,i)=>t>>i&1?1:-1);
let dlo=Array(n).fill(0),dhi=Array(n).fill(sc/2);
function relate(){for(let i=0;i<n;i++){let [a,b]=DS[i]>0?[X,Y]:[Y,X];dlo[i]=Math.max(dlo[i],b[0][i]-a[1][i]);dhi[i]=Math.min(dhi[i],b[1][i]-a[0][i]);if(dlo[i]>dhi[i])return false;
a[0][i]=Math.max(a[0][i],b[0][i]-dhi[i]);a[1][i]=Math.min(a[1][i],b[1][i]-dlo[i]);
b[0][i]=Math.max(b[0][i],a[0][i]+dlo[i]);b[1][i]=Math.min(b[1][i],a[1][i]+dhi[i]);if(a[0][i]>a[1][i]||b[0][i]>b[1][i])return false;}return true;}
if(!relate())return false;
for(let k=0;k<12;k++){let ch=0;for(let i=-1;i<n;i++){
  const a=i===-1?DS.map((_,j)=>[j,-1]):[[i,-2],...en[i]];
  const p=a.map(([j,e])=>e<0?(e===-1?1:2)*dlo[j]:Math.floor(L[e]*dlo[j]/sc));
  const q=a.map(([j,e])=>e<0?(e===-1?1:2)*dhi[j]:Math.ceil(U[e]*dhi[j]/sc));
  const pol=a.map(([j])=>DS[j]);
  let ss=p.reduce((r,v,h)=>r+(pol[h]>0?v:-q[h]),0),tt=q.reduce((r,v,h)=>r+(pol[h]>0?v:-p[h]),0);
  let vMin=i===-1||!(R>>i&1),vMax=i===-1||!(S>>i&1);
  if((vMin&&tt<0)||(vMax&&ss>0))return false;
  for(let h=0;h<a.length;h++){let [j,e]=a[h],sg=pol[h],low=dlo[j],high=dhi[j];
   let lb=sg>0?(vMin?q[h]-tt:0):(vMax?ss+q[h]:0);
   let ub=sg>0?(vMax?p[h]-ss:1e9):(vMin?tt+p[h]:1e9);
   if(ub<0)return false;
   if(e<0){let w=e===-1?1:2;low=Math.max(low,Math.floor(lb/w));high=Math.min(high,Math.ceil(ub/w));}
   else{let lo=L[e],hi=U[e];if(lb>0){if(!hi||!high)return false;lo=Math.max(lo,Math.floor(lb*sc/high));low=Math.max(low,Math.floor(lb*sc/hi));}
   if(ub<1e9){if(low)hi=Math.min(hi,Math.ceil(ub*sc/low));if(lo)high=Math.min(high,Math.ceil(ub*sc/lo));}
   if(lo>hi)return false;ch+=lo-L[e]+U[e]-hi;L[e]=lo;U[e]=hi;}
   if(low>high)return false;ch+=low-dlo[j]+dhi[j]-high;dlo[j]=low;dhi[j]=high;}
 }
 if(!relate())return false;if(!ch)break;
}
return true;}


const bits=m=>I.filter(i=>m>>i&1);
function energy(s,o,W){
 const A=I.map(i=>I.map(j=>i===j?2000000n:idx[i][j]<0?0n:BigInt(W[(s>>i^s>>j)&1][idx[i][j]]))),u=I.filter(i=>!(o>>i&1)),r=u.pop();
 return ldl(u.map(i=>u.map(j=>A[i][j]-A[i][r]-A[r][j]+A[r][r])))[0];
}
const masks=Array.from({length:1024},(_,i)=>i).filter(s=>!energy(s,0,defaultW));
const can=new Map;
function signs(o,p){
 const k=o+','+p;if(can.has(k))return can.get(k);
 const u=o&~p,v=p&~o,Z=o&p;
 const a=masks.flatMap(s=>[s,ALL^s]).filter(s=>(s&u)===u&&!(s&v)&&!energy(s,Z,defaultW));can.set(k,a);return a;
}
const clone=A=>A.map(row=>row.slice());
const hull=(U,V)=>U?U.map((r,h)=>r.map((x,i)=>h?Math.max(x,V[h][i]):Math.min(x,V[h][i]))):clone(V);
const stats={tests:0,miss:0,stable:0,order:0,passDirect:0,passPair:0,passCap:0,passBox:0};
function edgeTight(s,J,W){
 let [lo,hi]=W;
 for(let k=0;k<E.length;k++){
  const [i,j]=E[k];if((J>>i&1)||(J>>j&1))continue;
  let l=lo[k],h=hi[k];if(l===h)continue;
  const c=(s>>i^s>>j)&1;
  const B=clone(W), col=B[c];
  col[k]=c?l:h;if(!energy(s,J,B))continue;
  // All endpoint tests are rigorous half-box exclusions; no inference from a failure.
  for(let m=0;m<7&&h-l>1;m++){
   const q=(l+h)>>1;col[k]=q;
   if(energy(s,J,B)){if(c)l=q;else h=q;}else{if(c)h=q;else l=q;}
  }
  if(c)lo[k]=l;else hi[k]=h;
 }
 return !energy(s,J,W);
}
// Candidate order follows increasing coordinate 8; nonpositive tangent directions
// oriented by a positive 8 are on the same Lorentz sheet in a non-SPN table.
function order(T,A){
 const idx=T.map((_,i)=>i), L=idx.length;
 const zero=(i,j)=>!(T[i][1]&~T[j][0]);
 function next(p,rem){
  if(!rem.length)return true;
  for(const j of rem){
   if(p.some(i=>!A[i][j]))continue;
   if(p.some((i,k)=>zero(i,j)&&p.slice(k+1).some(h=>!zero(i,h)||!zero(h,j))))continue;
   if(next([...p,j],rem.filter(i=>i!==j)))return true;
  }
  return false;
 }
 return next([],idx);
}
function massFloor(W) {
 const hi=W[1], scale=1000, t=[
   I.map(i=>scale),
   I.map(i=>Math.round(2*sc*scale/(2*sc+en[i].reduce((z,[,e])=>z+hi[e],0))))
 ];
 let best=0;
 for(const v of t){
  let q=2*sc*v.reduce((z,x)=>z+x*x,0);
  E.forEach(([i,j],e)=>q+=2*hi[e]*v[i]*v[j]);
  const p=BigInt(v.reduce((x,y)=>x+y,0))*BigInt(sc);
  best=Math.max(best,Number(p*p/BigInt(q)));
 }
 return best;
}
const stableCache=new Map();
function suppress(T,W){
 const checked=new Map();
 for(const [o,g] of T){
  if(checked.has(g))continue;
  const t0=stableCache.get(g)??masks.map(t=>{
   const z=t&g,deleted=(!z||z===g)?g:0;
   return [t,deleted];
  }).filter(([t,d])=>!energy(t,d,defaultW));
  if(!stableCache.has(g))stableCache.set(g,t0);
  if(t0.every(([t,d])=>energy(t,d,W)))return true;
  checked.set(g,true);
 }
 return false;
}
function family(T,B,mode){
 const [lo,hi,ls,us]=B;
 let W=[lo.slice(),hi.slice()],X=ls.map((l,k)=>[l.slice(),us[k].slice()]);
 stats.tests++;
 for(let rr=0;rr<(mode?3:1);rr++){
  const sig=JSON.stringify([W,X]);
  // All contacts from every residual pattern are imposed, including exact omitted coordinates.
  for(let s=0;s<5;s++){
   const mf=massFloor(W);
   for(let i=0;i<T.length;i++){
    const [l,u]=X[i],sum=u.reduce((a,b)=>a+b,0);
    if(sum<mf)return null;
    for(let j=0;j<n;j++)l[j]=Math.max(l[j],mf-(sum-u[j]));
    if(sweep(W,X[i],T[i][0],T[i][1])<0)return null;
   }
  }
  if(suppress(T,W)){stats.stable++;return null;}
  const orient=T.map(()=>T.map(()=>false));
  for(let a=0;a<T.length;a++)for(let b=a+1;b<T.length;b++){
   const [o,g]=T[a],[p,h]=T[b],J=o&p;let U=null,Y=null,Z=null;
   for(const t of signs(o,p)){
    if(energy(t,J,W))continue;stats.passDirect++;
    const cW=clone(W),A=clone(X[a]),B=clone(X[b]);
    if(!both(cW,A,B,o,p,t,10,g,h))continue;stats.passPair++;
    if(energy(t,J,cW))continue;stats.passCap++;
    if(mode&&(!edgeTight(t,J,cW)||!both(cW,A,B,o,p,t,10,g,h)||energy(t,J,cW)))continue;
    stats.passBox++;if(t>>8&1)orient[a][b]=true;else orient[b][a]=true;U=hull(U,cW);Y=hull(Y,A);Z=hull(Z,B);
   }
   if(!U){stats.miss++;return null;}
   W=U;X[a]=Y;X[b]=Z;
  }
  if(!order(T,orient)){stats.order++;return null;}
  if(sig===JSON.stringify([W,X]))break;
 }
 return [W,X];
}

const src=process.argv[2]??'refine-1.json.clauses.json.left.json';
const data=JSON.parse(fs.readFileSync(src,'utf8')),out=[],counts={single:0,order:0,kept:0}, trace=[];
function ordered(T,S,trim7){
 function allows(a,b){
   const data=S.find(t=>t[0]===Math.min(a,b)&&t[1]===Math.max(a,b));
   if(trim7&&(T[a][0]&128)&&!(T[b][0]&128))return false;
   if(!data)return true;
   return data[2].some(t=>Boolean(t>>8&1)===(a<b)&&(!trim7||Boolean((t>>7^t>>8)&1)));
 }
 function dfs(P,U){
  if(!U.length)return true;
  for(const j of U)if(P.every(a=>allows(a,j))){
   if(dfs([...P,j],U.filter(i=>i!==j)))return true;
  }
  return false;
 }
 return dfs([],T.map((_,i)=>i));
}
for(const [i,row] of data.entries()){
 const [T,[W,X],S]=row; const omit7=T.some(x=>x[0]&128);
 if(T.some(([o,g])=>{if(g&(g-1))return false;const r=o&~g;return masks.every(s=>!(s&r)||(s&r)===r||energy(s,g,W));})){counts.single++;trace.push([i,"principal"]);continue;}
 if(!ordered(T,S,omit7)){counts.order++;trace.push([i,"order"]);continue;}
 out.push(row);counts.kept++;
}
console.log({before:data.length,counts});
fs.writeFileSync('final-shelf.json',JSON.stringify(out));
fs.writeFileSync('final-shelf.trace.json',JSON.stringify(trace));
