// Replays stored nonnegative integer multipliers. No optimizer or network access.
const fs=require("node:fs"), path=require("node:path"), zlib=require("node:zlib");
const text=x=>console.log(JSON.stringify(x));
const frozen=JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(__dirname,"multipliers.json.gz"))).toString("utf8"));
let cursor=0;
const yInts=z=>z.yint;
function phase(A,b){
 const f=frozen[cursor++];
 if(!f||!f.flag||f.rows!==b.length||f.cols!==A[0].length)throw Error("certificate/table size");
 const yint=Array(b.length).fill(0n);
 for(const [i,w] of f.m){if(!Number.isInteger(i)||i<0||i>=b.length||yint[i])throw Error("coefficient index");
   const c=BigInt(w);if(c<=0n)throw Error("nonpositive coefficient");yint[i]=c;}
 return {yint};
}
const graph={"g":[114,1541,2186,788,3081,3201,1793,804,2248,202,114,308],"N":[[1,4,5,6],[0,2,9,10],[1,3,7,11],[2,4,8,9],[0,3,10,11],[0,7,10,11],[0,8,9,10],[2,5,8,9],[3,6,7,11],[1,3,6,7],[1,4,5,6],[2,4,5,8]],"E":[[0,1],[1,2],[2,3],[0,4],[3,4],[0,5],[0,6],[2,7],[5,7],[3,8],[6,8],[7,8],[1,9],[3,9],[6,9],[7,9],[1,10],[4,10],[5,10],[6,10],[2,11],[4,11],[5,11],[8,11]]};
const {E,N,g}=graph, n=12,A=293n,B=500n,D=2n*B,k=D-3n*A;
const chosen=[0,10,1,6]; const cand=[820,821,822,884,886,1844,1845];
function ldl(Mat){let M=Mat.map(r=>r.slice()),p=1n;for(let j=0;j<M.length;j++){let d=M[j][j];if(d<=0n)return [false,j,String(d)];for(let r=j+1;r<M.length;r++)for(let c=r;c<M.length;c++){let u=(M[r][c]*d-M[r][j]*M[c][j]);if(u%p!==0n)throw Error('bareiss');M[c][r]=M[r][c]=u/p;}p=d;}return [true];}
function matrix(mask,dels=[],edits={}){let V=Array.from({length:n},(_,i)=>i).filter(i=>!dels.includes(i)),p=V.pop(),t=V.length;
function a(i,j){if(i===j)return D;let k=Math.min(i,j)*12+Math.max(i,j);if(edits[k]!==undefined)return edits[k];if(!((g[i]>>j)&1))return 0n;return ((mask>>i^mask>>j)&1)?A:0n;}
return V.map(i=>V.map(j=>a(i,j)-a(i,p)-a(j,p)+a(p,p)));}
const sc=1000000, ca=586000, K=Math.floor(sc*sc/ca-1.5*sc);
const elist=E.map(([u,v],e)=>[u,v,e]), en=N.map((ns,i)=>ns.map(j=>[j,E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))]));
const initlaw=O=>{let X=[Array(n).fill(0),Array.from({length:n},(_,i)=>O>>i&1?0:sc/2)];for(let i=0;i<n;i++)if(O>>i&1)for(let j of N[i])X[0][j]=K;return X;};
function sweep(W,X,O,R=O){let [L,U]=W,[l,u]=X,change=0;
  for(let i=0;i<n;i++){
    const p=en[i].map(([j,e])=>Math.floor(L[e]*l[j]/sc)), q=en[i].map(([j,e])=>Math.ceil(U[e]*u[j]/sc));
    const sumP=p.reduce((x,v)=>x+v,0),sumQ=q.reduce((x,v)=>x+v,0);
    if(sumQ+2*u[i]<sc||(!(R>>i&1)&&sumP+2*l[i]>sc))return -1;
    if(!(R>>i&1)){let lo=Math.max(l[i], Math.floor((sc-sumQ)/2)), hi=Math.min(u[i],Math.ceil((sc-sumP)/2));if(lo>hi)return -1;change+=lo-l[i]+u[i]-hi;l[i]=lo;u[i]=hi;}
    for(let h=0;h<4;h++){let [j,e]=en[i][h],loE=L[e],hiE=U[e],loM=l[j],hiM=u[j];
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
function start(O,P,aa){let W=[E.map(([u,v])=>((O>>u|O>>v|P>>u|P>>v)&1)?2*sc-3*ca:0),E.map(()=>ca)];
for(let data of aa)for(let [e,x] of data)W[0][e]=Math.max(W[0][e],x*2000);
return W;}

function contrast(W,X,Y,R,S,t){let [L,U]=W, DS=Array.from({length:n},(_,i)=>t>>i&1?1:-1);
let dlo=Array(12).fill(0),dhi=Array(12).fill(sc/2);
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

function LP(q,buds,mode=0){let {O,P,R,S,s,X,Y,W}=q, m=2*n+E.length, eq=[],rhs=[];
function row(pairs,b){let a=Array(m).fill(0);for(let [i,c] of pairs)a[i]+=c;eq.push(a);rhs.push(b);}
function bounds(i,lo,hi){row([[i,1]],hi);if(lo>0)row([[i,-1]],-lo);}
for(let i=0;i<n;i++){bounds(i,X[0][i]/sc,X[1][i]/sc);bounds(i+n,Y[0][i]/sc,Y[1][i]/sc);
  let z=s>>i&1?1:-1;row([[i,z],[i+n,-z]],0);}
for(let k=0;k<E.length;k++)bounds(2*n+k,(ca-W[1][k])/sc,(ca-W[0][k])/sc);
for(let s of [-1,1])row(Array.from({length:2*n},(_,k)=>[k,k<n?s:-s]),0);
for(let b of buds)row(b.map(([e,v])=>[2*n+e,sc/(ca-v*2000)]),1);
for(let t=0;t<2;t++)for(let i=0;i<n;i++){let E0=en[i],rows=[[t*n+i,2],...E0.map(([j])=>[t*n+j,ca/sc])],V=t?Y:X;
  if(!((t?S:R)>>i&1))row([...rows,...E0.map(([j,e])=>[e+2*n,-V[1][j]/sc])],1);
  row([...rows.map(([i,c])=>[i,-c]),...E0.map(([j,e])=>[e+2*n,V[0][j]/sc])],-1);
}
return {eq,rhs};}

function budget(s,D,W){let out=[];for(let k=0;k<E.length;k++){let [i,j]=E[k];if(D.includes(i)||D.includes(j)||!(((s>>i)^(s>>j))&1))continue;
 let ed={};E.forEach(([i,j],e)=>ed[i*12+j]=BigInt(((s>>i)^(s>>j))&1?586000:W[0][e]));
 let lo=-1n,hi=293n;while(hi-lo>1n){let md=(lo+hi)/2n;ed[12*i+j]=md*2000n;
 let M=matrix(s,D,ed).map((r,i)=>r.map((x,j)=>x+BigInt(i===j?3998000:1999000)));
 if(ldl(M)[0])lo=md;else hi=md;}
 if(lo>=0n)out.push([k,Number(lo)]);}
return out;}
function cert(eq,rhs,bd,z){
 let y=yInts(z), big=1000000000000000000n;
 let lower=Array(eq[0].length).fill(0n),upper=0n,N=2*12+2*12+2*E.length+2;
 // LP bounds add a row for lower endpoint only if strictly positive. Derive budget row index from fixed # final contact rows supplied separately.
 let idx=eq.map((r,i)=>i).filter(i=>rhs[i]===1&&eq[i].slice(0,24).every(x=>x===0)&&eq[i].slice(24).some(x=>x>1));
 if(idx.length!==bd.filter(t=>t.length).length)throw Error('bud');
 let budgets=Object.fromEntries(idx.map((i,k)=>[i,bd.filter(t=>t.length)[k]]));
 const floor=(n,d)=>n>=0n?n/d:(n-d+1n)/d, ceil=(n,d)=>n>=0n?(n+d-1n)/d:n/d;
 for(let i=0;i<eq.length;i++)if(y[i]){
 upper+=ceil(y[i]*BigInt(Math.round(rhs[i]*1e6))*1000n,1n);
 if(budgets[i]){for(let [j,e] of budgets[i])lower[j+24]+=floor(y[i]*1000000000000000n,BigInt(586000-2000*e));}
 else for(let j=0;j<eq[i].length;j++)lower[j]+=y[i]*BigInt(Math.round(eq[i][j]*1e6))*1000n;
 }
 let low=lower.reduce((s,v)=>s+(v<0n?v:0n),0n);if(low<=upper)throw Error('bad Farkas '+low+' '+upper);return {y:y.map(String),low:String(low),upper:String(upper),margin:String(low-upper)};
}

const cert3=(()=>{function cert(eq,rhs,bd,z){
 let y=yInts(z), big=1000000000000000000n;
 let lower=Array(eq[0].length).fill(0n),upper=0n,N=2*12+2*12+2*E.length+2;
 // LP bounds add a row for lower endpoint only if strictly positive. Derive budget row index from fixed # final contact rows supplied separately.
 let idx=eq.map((r,i)=>i).filter(i=>rhs[i]===1&&eq[i].slice(0,36).every(x=>x===0)&&eq[i].slice(36).some(x=>x>1));
 if(idx.length!==bd.filter(t=>t.length).length)throw Error('bud');
 let budgets=Object.fromEntries(idx.map((i,k)=>[i,bd.filter(t=>t.length)[k]]));
 const floor=(n,d)=>n>=0n?n/d:(n-d+1n)/d, ceil=(n,d)=>n>=0n?(n+d-1n)/d:n/d;
 for(let i=0;i<eq.length;i++)if(y[i]){
 upper+=ceil(y[i]*BigInt(Math.round(rhs[i]*1e6))*1000n,1n);
 if(budgets[i]){for(let [j,e] of budgets[i])lower[j+36]+=floor(y[i]*1000000000000000n,BigInt(586000-2000*e));}
 else for(let j=0;j<eq[i].length;j++)lower[j]+=y[i]*BigInt(Math.round(eq[i][j]*1e6))*1000n;
 }
 let low=lower.reduce((s,v)=>s+(v<0n?v:0n),0n);if(low<=upper)throw Error('bad Farkas '+low+' '+upper);return {y:y.map(String),low:String(low),upper:String(upper),margin:String(low-upper)};
}
return cert;})();
function LP3(q,bd){
 let {O,P,s,z,v,X,Y,Z,W,middle=80}=q,m=3*n+E.length, eq=[],rhs=[],Q=[X,Y,Z],R=[O,middle,P];
 function row(pairs,b){let a=Array(m).fill(0);for(let [i,c] of pairs)a[i]+=c;eq.push(a);rhs.push(b);}
 function bounds(i,lo,hi){row([[i,1]],hi);if(lo>0)row([[i,-1]],-lo);}
 for(let t=0;t<3;t++)for(let i=0;i<n;i++)bounds(t*n+i,Q[t][0][i]/sc,Q[t][1][i]/sc);
 for(let [a,b,mask] of [[0,1,s],[1,2,z],[0,2,v]]){for(let i=0;i<n;i++){let sg=mask>>i&1?1:-1;row([[a*n+i,sg],[b*n+i,-sg]],0);}
 for(let sg of [-1,1])row([...Array(n).keys()].flatMap(i=>[[a*n+i,sg],[b*n+i,-sg]]),0);}
 for(let k=0;k<E.length;k++)bounds(3*n+k,(ca-W[1][k])/sc,(ca-W[0][k])/sc);
 for(let b of bd)if(b.length)row(b.map(([e,v])=>[3*n+e,sc/(ca-v*2000)]),1);
 for(let t=0;t<3;t++)for(let i=0;i<n;i++){let E0=en[i],rows=[[t*n+i,2],...E0.map(([j])=>[t*n+j,ca/sc])],V=Q[t];
 if(!(R[t]>>i&1))row([...rows,...E0.map(([j,e])=>[e+3*n,-V[1][j]/sc])],1);
 row([...rows.map(([j,a])=>[j,-a]),...E0.map(([j,e])=>[e+3*n,V[0][j]/sc])],-1);}
 return {eq,rhs};}
const pop=o=>o.toString(2).replace(/0/g,"").length,star=o=>Array.from({length:n},(_,i)=>i).filter(i=>o>>i&1), valid=o=>!N.some((ns,i)=>(o>>i&1)&&ns.some(j=>o>>j&1));
const Os=Array.from({length:1<<12},(_,i)=>i).filter(o=>pop(o)>=2&&valid(o)&&chosen.some(i=>o>>i&1));
const mp=820,mn=2184;
const assertOK=(yes)=>{if(!yes)throw Error("certificate failed");};
function actualcut(s,D,W){let ed={}; E.forEach(([i,j],k)=>ed[i*12+j]=BigInt(W[((s>>i)^(s>>j))&1][k]));return matrix(s,D,ed).map((r,i)=>r.map((x,j)=>x+BigInt(i===j?3998000:1999000)));}

const OS=Array.from({length:1<<12},(_,x)=>x).filter(o=>pop(o)>=2&&valid(o));
const pos=820,neg=2184, TW=1025, WQ=(1<<0)|(1<<10)|(1<<1)|(1<<6), bnds=require('./geometry.cjs').structure()[0];
const mm=new Map(bnds.map(([s,d,w])=>[s+','+d,w]));
const d0=[820,1844],d10=[820,821];
function bounds(tags,omissions){
 const L=E.map(([i,j])=>((WQ>>i&1)&&(WQ>>j&1))?242600:0),H=E.map(()=>586000);
 for(const o of omissions)for(let k=0;k<E.length;k++){const [i,j]=E[k];if((o>>i|o>>j)&1)L[k]=Math.max(L[k],242000);}
 for(const [s,d] of tags){const x=mm.get(s+','+d); if(!x)throw Error("missing necessary chart"); for(let i=0;i<E.length;i++){L[i]=Math.max(L[i],x[0][i]*1000);H[i]=Math.min(H[i],x[1][i]*1000);}}
 return L.some((x,k)=>x>H[k])?null:[L,H];
}
function same() {
 let stat=[0,0,0],out=[];
 for(const O of OS)if((O&TW)===1&&!(O&neg)&&(O&pos))for(const P of OS)if((P&TW)===1024&&!(P&pos)&&(P&neg)){
 const [s,z,v]=[820,821,821]; if(((O&~TW)&~s)||((TW&~O)&s)||((TW&~P)&~z)||((P&~TW)&z)||((O&~P)&~v)||((P&~O)&v))continue;stat[0]++;
 const W=bounds([[s,0],[z,10],[v,-1]],[O,TW,P]);if(!W)continue;
 const X=initlaw(O),Y=initlaw(TW),Z=initlaw(P);let good=true;
 for(let k=0;k<15;k++)if(!both(W,X,Y,O,TW,s,2)||!both(W,Y,Z,TW,P,z,2)||!both(W,X,Z,O,P,v,2)){good=false;break;}
 if(!good)continue;stat[1]++;
 if(ldl(actualcut(s,[0],W))[0]||ldl(actualcut(z,[10],W))[0]||ldl(actualcut(v,[],W))[0])continue;
 stat[2]++;
 const BD=[budget(s,[0],W),budget(z,[10],W),budget(v,[],W)],Q={O,P,s,z,v,X,Y,Z,W,middle:TW};
 const {eq,rhs}=LP3(Q,BD),f=phase(eq,rhs);
 cert3(eq,rhs,BD,f);}
 assertOK(JSON.stringify(stat)==="[49,9,9]");text({branch:"same-shore interior",stat});
}
function endpoints(mode) {
 let stat=[0,0,0,0,0,0,0],out=[];
 for(const O of OS)if((O&1)&&!(O&neg))for(const P of OS)if((P&1024)&&!(P&pos)){
 let R=(O&pos)|1, S=(P&neg)|1024;
 if(mode==="mixed"){R=513;S=3072;if((O&R)!==R||(P&S)!==S||(O&TW)===TW&&(P&TW)===TW)continue;}
 if(mode==="pureL"){R=1;if((O&TW)!==TW||(P&TW)!==1024||!(O&pos)||!(P&neg))continue;}
 if(mode==="pureH"){S=1024;if((O&TW)!==1||(P&TW)!==TW||!(O&pos)||!(P&neg))continue;}
 if(pop(O)===2&&O!==R||pop(P)===2&&P!==S)continue;
 const D=star(O&P);
 for(const t of cand){if(((O&~P)&~t)||((P&~O)&t)||ldl(matrix(t,D))[0])continue;stat[0]++;
 for(const v of d0)for(const w of d10){stat[1]++; let W=bounds([[v,0],[w,10],[t,-1]],[O,P]);if(!W)continue;
 let X=initlaw(O),Y=initlaw(P);stat[2]++;
 if(!both(W,X,Y,O,P,t,36,R,S))continue;stat[3]++;
 if(ldl(actualcut(v,[0],W))[0]||ldl(actualcut(w,[10],W))[0]||ldl(actualcut(t,D,W))[0])continue;stat[4]++;
 const BD=[budget(v,[0],W),budget(w,[10],W),budget(t,D,W)],Q={O,P,R,S,s:t,X,Y,W};
  const {eq,rhs}=LP(Q,BD),z=phase(eq,rhs);cert(eq,rhs,BD,z);stat[5]++;
 }}}
 assertOK(JSON.stringify(stat)===JSON.stringify({mixed:[80,320,320,94,94,94,0],pureL:[98,392,392,92,92,92,0],pureH:[98,392,392,100,100,100,0]}[mode]));text({branch:mode,stat});
}

function leaf() {
 const own=i=>cand.filter(s=>mm.has(s+','+i)).filter(s=>!(s>>i&1)||!mm.has((s^(1<<i))+','+i));
 const i=1,j=6, stat=[0,0,0,0];
 for(const O of OS.filter(u=>(u>>i&1)&&!(u&neg)))for(const P of OS.filter(u=>(u>>j&1)&&!(u&pos))){
  if(pop(O)===2&&(O>>j&1)||pop(P)===2&&(P>>i&1))continue;
  const R=(1<<i)|(O&pos), S=(1<<j)|(P&neg),D=star(O&P);
  for(const t of cand){
   if(((O&~P)&~t)||((P&~O)&t)||ldl(matrix(t,D))[0])continue;
   stat[0]++;
   for(const v of own(i))for(const w of own(j)){
    stat[1]++;const W=bounds([[t,-1],[v,i],[w,j]],[O,P]);if(!W)continue;
    const X=initlaw(O),Y=initlaw(P);stat[2]++;
    if(!both(W,X,Y,O,P,t,26,R,S))continue;
    stat[3]++;
   }
  }
 }
 assertOK(JSON.stringify(stat)==="[189,756,189,0]");text({branch:"leaf extrema",stat});
}

function central() {
 const J=[0,10], s=3275,base=[E.map(()=>0),E.map(()=>ca)],es=budget(s,J,base);let cnt=[0,0,0,0];
 for(const O of OS.filter(o=>(o&TW)===TW)){
  cnt[0]++;const W=start(O,O,[es]),X=initlaw(O),Y=initlaw(O);
  if(!both(W,X,Y,O,O,s,30)){cnt[1]++;continue;}
  if(ldl(actualcut(s,J,W))[0]){cnt[2]++;continue;}
  const bd=[budget(s,J,W)],{eq,rhs}=LP({O,P:O,R:O,S:O,s,X,Y,W},bd);
  cert(eq,rhs,bd,phase(eq,rhs));cnt[3]++;
 }
 assertOK(JSON.stringify(cnt)==="[16,13,0,3]");text({branch:"central uniqueness",stat:cnt});
}
central();leaf();same();endpoints("pureL");endpoints("pureH");endpoints("mixed");
assertOK(cursor===frozen.length&&cursor===298);
text({integerFarkas:cursor,status:"PASS"});
