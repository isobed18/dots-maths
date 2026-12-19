// Default mode replays stored nonnegative integer multipliers. Only --record uses floating simplex search.
const fs=require("node:fs"), path=require("node:path"), zlib=require("node:zlib");
const text=x=>console.log(JSON.stringify(x));
const record=process.argv.includes("--record");
const certfile=path.join(__dirname,"multipliers.json.gz");
const frozen=record?[]:JSON.parse(zlib.gunzipSync(fs.readFileSync(certfile)).toString("utf8"));
let cursor=0;
const yInts=z=>{if(!z.yint)throw Error("missing exact multipliers");return z.yint;};
function phase(A,b){
  if(record){
    const z=phaseCandidate(A,b);
    const yint=(z.y??[]).map(y=>BigInt(Math.max(0,Math.round(y*1e9))));
    frozen.push({rows:b.length,cols:A[0].length,flag:z.val< -1e-8,
      m:yint.flatMap((x,i)=>x?[[i,String(x)]]:[])});
    return {...z,yint};
  }
  const f=frozen[cursor++];if(!f||f.rows!==b.length||f.cols!==A[0].length)throw Error("certificate/table size");
  const yint=Array(b.length).fill(0n);
  for(const [i,w] of f.m){if(!Number.isInteger(i)||i<0||i>=b.length||yint[i])throw Error("coefficient index");
    const c=BigInt(w);if(c<=0n)throw Error("negative coefficient");yint[i]=c;}
  return {val:f.flag?-1:0,yint};
}
const graph={"g":[114,645,3082,788,3081,897,1665,2146,3112,106,340,404],"N":[[1,4,5,6],[0,2,7,9],[1,3,10,11],[2,4,8,9],[0,3,10,11],[0,7,8,9],[0,7,9,10],[1,5,6,11],[3,5,10,11],[1,3,5,6],[2,4,6,8],[2,4,7,8]],"E":[[0,1],[0,4],[0,5],[0,6],[1,2],[1,7],[1,9],[2,3],[2,10],[2,11],[3,4],[3,8],[3,9],[4,10],[4,11],[5,7],[5,8],[5,9],[6,7],[6,9],[6,10],[7,11],[8,10],[8,11]]};const load=k=>{if(k==="type5g")return graph;};
const {E,N,g}=load("type5g"), n=12,A=293n,B=500n,D=2n*B,k=D-3n*A;
const chosen=[0,10,4,6]; const cand=[901,916,917,980,981,1925,1941];
function ldl(Mat){let M=Mat.map(r=>r.slice()),p=1n;for(let j=0;j<M.length;j++){let d=M[j][j];if(d<=0n)return [false,j,String(d)];for(let r=j+1;r<M.length;r++)for(let c=r;c<M.length;c++){let u=(M[r][c]*d-M[r][j]*M[c][j]);if(u%p!==0n)throw Error('bareiss');M[c][r]=M[r][c]=u/p;}p=d;}return [true];}
function matrix(mask,dels=[],edits={}){let V=Array.from({length:n},(_,i)=>i).filter(i=>!dels.includes(i)),p=V.pop(),t=V.length;
function a(i,j){if(i===j)return D;let k=Math.min(i,j)*12+Math.max(i,j);if(edits[k]!==undefined)return edits[k];if(!((g[i]>>j)&1))return 0n;return ((mask>>i^mask>>j)&1)?A:0n;}
return V.map(i=>V.map(j=>a(i,j)-a(i,p)-a(j,p)+a(p,p)));}
function cond(mask,del,v){const U=N[v].filter(i=>i!==del&&!(((mask>>i)^(mask>>v))&1)),q=U.length;
let V=[],p=D-BigInt(4-q)*A-BigInt(q)*k;if(p<0n)p=0n;let Q=A-k;
function add(x){let edits={};for(let u=0;u<q;u++){const i=U[u],h=Math.min(i,v)*12+Math.max(i,v);edits[h]=k+x[u];}V.push({edits,x:x.map(String)});}
if(!q){add([]);return V;}
if(p===0n){add(Array(q).fill(0n));return V;}
for(let m=0;m<1<<q;m++)for(let j=0;j<q;j++)if(!(m>>j&1)){let x=U.map((_,i)=>m>>i&1?Q:0n),r=p-x.reduce((s,u)=>s+u,0n);if(r<0n||r>Q)continue;x[j]=r;add(x);}
if(!V.length)throw Error('infeasible');return V;
}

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

const {pairBase}=(()=>{const sc=1000000, ca=586000, K=Math.floor(sc*sc/ca-1.5*sc);
const elist=E.map(([u,v],e)=>[u,v,e]), en=N.map((ns,i)=>ns.map(j=>[j,E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))]));
const initlaw=O=>{let X=[Array(n).fill(0),Array.from({length:n},(_,i)=>O>>i&1?0:sc/2)];for(let i=0;i<n;i++)if(O>>i&1)for(let j of N[i])X[0][j]=K;return X;};
function sweep(W,X,O){let [L,U]=W,[l,u]=X,change=0;
  for(let i=0;i<n;i++){
    const p=en[i].map(([j,e])=>Math.floor(L[e]*l[j]/sc)), q=en[i].map(([j,e])=>Math.ceil(U[e]*u[j]/sc));
    const sumP=p.reduce((x,v)=>x+v,0),sumQ=q.reduce((x,v)=>x+v,0);
    if(sumQ+2*u[i]<sc||(!(O>>i&1)&&sumP+2*l[i]>sc))return -1;
    if(!(O>>i&1)){let lo=Math.max(l[i], Math.floor((sc-sumQ)/2)), hi=Math.min(u[i],Math.ceil((sc-sumP)/2));if(lo>hi)return -1;change+=lo-l[i]+u[i]-hi;l[i]=lo;u[i]=hi;}
    for(let h=0;h<4;h++){let [j,e]=en[i][h],loE=L[e],hiE=U[e],loM=l[j],hiM=u[j];
       let d=sc-(sumQ-q[h])-2*u[i], b=sc-(sumP-p[h])-2*l[i];
       if(d>0){if(!hiE||!hiM)return -1;loE=Math.max(loE,Math.floor(d*sc/hiM));loM=Math.max(loM,Math.floor(d*sc/hiE));}
       if(!(O>>i&1)){if(b<0)return -1;if(loM)hiE=Math.min(hiE,Math.ceil(b*sc/loM));if(loE)hiM=Math.min(hiM,Math.ceil(b*sc/loE));}
       if(loE>hiE||loM>hiM)return -1;change+=loE-L[e]+U[e]-hiE+loM-l[j]+u[j]-hiM;L[e]=loE;U[e]=hiE;l[j]=loM;u[j]=hiM;
    }
  }
return change;}
function pairBase(W,X,Y,O,P,s,nitr=8){for(let r=0;r<nitr;r++){let d1=sweep(W,X,O);if(d1<0)return false;let d2=sweep(W,Y,P);if(d2<0)return false;
  for(let i=0;i<n;i++){let [a,b]=(s>>i&1)?[X,Y]:[Y,X]; if(a[0][i]>b[1][i])return false;a[1][i]=Math.min(a[1][i],b[1][i]);b[0][i]=Math.max(b[0][i],a[0][i]);}
  for(let [a,b] of [[X,Y],[Y,X]]){let al=a[0].reduce((x,v)=>x+v,0),bu=b[1].reduce((x,v)=>x+v,0);if(al>bu)return false;for(let i=0;i<n;i++){a[1][i]=Math.min(a[1][i],bu-al+a[0][i]);b[0][i]=Math.max(b[0][i],al-bu+b[1][i]);}}
  if(!d1&&!d2&&r>0)break;
}return true;}
function start(O,P,aa){let W=[E.map(([u,v])=>((O>>u|O>>v|P>>u|P>>v)&1)?2*sc-3*ca:0),E.map(()=>ca)];
for(let data of aa)for(let [e,x] of data)W[0][e]=Math.max(W[0][e],x*2000);
return W;}
return {pairBase};})();

function phaseCandidate(A,b){
 const m=b.length,n=A[0].length,eps=1e-9; let B=Array.from({length:m},(_,i)=>i+n),N=Array.from({length:n+1},(_,j)=>j===n?-1:j);
 const D=A.map((a,i)=>Float64Array.from([...a,-1,b[i]]));D.push(new Float64Array(n+2),new Float64Array(n+2));D[m+1][n]=1;
 function pivot(r,s){const inv=1/D[r][s];for(let i=0;i<m+2;i++)if(i!==r){const f=D[i][s]*inv;if(Math.abs(f)>1e-20)for(let j=0;j<n+2;j++)if(j!==s)D[i][j]-=f*D[r][j];D[i][s]=-f;}
 for(let j=0;j<n+2;j++)if(j!==s)D[r][j]*=inv;D[r][s]=inv;[B[r],N[s]]=[N[s],B[r]];}
 let row=0;for(let i=1;i<m;i++)if(D[i][n+1]<D[row][n+1])row=i;if(D[row][n+1]>=-eps)return {val:0};
 pivot(row,n);
 let steps=0;
 while(steps++<8000){let s=0;for(let j=1;j<=n;j++)if(D[m+1][j]<D[m+1][s]-eps||(Math.abs(D[m+1][j]-D[m+1][s])<=eps&&N[j]<N[s]))s=j;if(D[m+1][s]>=-eps)break;let r=-1;for(let i=0;i<m;i++)if(D[i][s]>eps){if(r<0||D[i][n+1]/D[i][s]<D[r][n+1]/D[r][s]-eps||(Math.abs(D[i][n+1]/D[i][s]-D[r][n+1]/D[r][s])<=eps&&B[i]<B[r]))r=i;}if(r<0)return {val:NaN};pivot(r,s);}
 let y=Array(m).fill(0);for(let j=0;j<=n;j++)if(N[j]>=n)y[N[j]-n]=D[m+1][j];return {val:D[m+1][n+1],steps,y};
}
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
const mp=900,mn=2090;
const assertOK=(yes)=>{if(!yes)throw Error("certificate failed");};
function actualcut(s,D,W){let ed={}; E.forEach(([i,j],k)=>ed[i*12+j]=BigInt(W[((s>>i)^(s>>j))&1][k]));return matrix(s,D,ed).map((r,i)=>r.map((x,j)=>x+BigInt(i===j?3998000:1999000)));}
function opposite(){
 let total=0;
 for(let O of Os)if((O&1025)===1025)for(let P of Os)if((P&80)===80)for(let s of [1925,3115]){
 if(((O&~P)&~s)||((P&~O)&s))continue;total++;
 assertOK(!pairBase(start(O,P,[]),initlaw(O),initlaw(P),O,P,s,30));
 }
 assertOK(total===32);text({opposite:total});
}
function pure(){
 let stat=[0,0,0],min=null;
 const ls={};for(let [i,s] of [[0,916],[0,980],[10,901],[10,917]])ls[i+","+s]=budget(s,[i],[E.map(()=>0),E.map(()=>586000)]);
 for(let O of [1153,1537,1665])for(let P of Os.filter(x=>x&1024&&!(x&mp)))for(let S of [1032,3072,3080])if((S&P)===S&&(pop(P)>2||S===P)){
 let D=star(O&P);for(let s of cand)if(!((O&~P)&~s)&&!((P&~O)&s)&&!ldl(matrix(s,D))[0]){
 stat[0]++;
 for(let v of [916,980])for(let w of [901,917]){
 let W=start(O,P,[ls["0,"+v],ls["10,"+w]]),X=initlaw(O),Y=initlaw(P);stat[1]++;
 if(!both(W,X,Y,O,P,s,20,1,S))continue;
 if(ldl(actualcut(v,[0],W))[0]||ldl(actualcut(w,[10],W))[0]||ldl(actualcut(s,D,W))[0])continue;
 stat[2]++;let bd=[budget(v,[0],W),budget(w,[10],W)],{eq,rhs}=LP({O,P,R:1,S,s,X,Y,W},bd),proof=cert(eq,rhs,bd,phase(eq,rhs));
 let d=BigInt(proof.margin);if(min===null||d<min)min=d;
 }}}
 assertOK(stat.join(",")==="240,960,32");text({pure:stat,min:min?.toString()});
}
function triple(){
 let stat=[0,0,0],min=null;
 const C0=80;
 for(let O of Os.filter(x=>x&1&&!(x&(mn|1024))))for(let P of Os.filter(x=>x&1024&&!(x&(mp|1))))for(let s of [901,1925])for(let z of [980,981])for(let v of [901,917,981]){
 if(((O&~C0)&~s)||((C0&~O)&s)||((C0&~P)&~z)||((P&~C0)&z)||((O&~P)&~v)||((P&~O)&v))continue;
 let W=start(O,P,[]),HW=start(C0,0,[]);W[0]=W[0].map((e,i)=>Math.max(e,HW[0][i]));let X=initlaw(O),Y=initlaw(C0),Z=initlaw(P),good=true;stat[0]++;
 for(let k=0;k<12;k++)if(!pairBase(W,X,Y,O,C0,s,2)||!pairBase(W,Y,Z,C0,P,z,2)||!pairBase(W,X,Z,O,P,v,2)){good=false;break;}
 if(!good)continue;stat[1]++;
 if(!pairBase(W,X,Y,O,C0,s,10)||!pairBase(W,Y,Z,C0,P,z,10)||!pairBase(W,X,Z,O,P,v,10))continue;
 stat[2]++;
 let bd=[s,z,v].map(x=>budget(x,[],W)),{eq,rhs}=LP3({O,P,s,z,v,X,Y,Z,W},bd),proof=cert3(eq,rhs,bd,phase(eq,rhs));let d=BigInt(proof.margin);if(min===null||d<min)min=d;
 }
 assertOK(stat.join(",")==="2700,93,93");text({triple:stat,min:min?.toString()});
}



function mc(q,bd){
 let {O,P,R,S,s,X,Y,W}=q;
 let base=LP(q,bd),old=base.eq[0].length,eq=base.eq.map(a=>[...a,...Array(4*E.length).fill(0)]),rhs=base.rhs.slice(),n0=eq[0].length;
 function line(pairs,b){let a=Array(n0).fill(0);for(let [i,c] of pairs)a[i]+=c;eq.push(a);rhs.push(b);}
 let map=(t,e,f)=>old+(t*E.length+e)*2+f;
 for(let t=0;t<2;t++){let V=t?Y:X;
 for(let e=0;e<E.length;e++){let [i,j]=E[e],d=2*n+e,ld=(ca-W[1][e])/sc,ud=(ca-W[0][e])/sc;
 for(let f=0;f<2;f++){let h=f?i:j,a=t*n+h,p=map(t,e,f),l=V[0][h]/sc,u=V[1][h]/sc;
 line([[p,-1],[a,ld],[d,l]],ld*l);line([[p,-1],[a,ud],[d,u]],ud*u);
 line([[p,1],[a,-ld],[d,-u]],-ld*u);line([[p,1],[a,-ud],[d,-l]],-ud*l);
 }}
 for(let i=0;i<n;i++){
 let row=[[t*n+i,2],...en[i].flatMap(([j,e])=>[[t*n+j,ca/sc],[map(t,e,i>j?1:0),-1]])];
 if(!((t?S:R)>>i&1))line(row,1);
 line(row.map(([j,a])=>[j,-a]),-1);
 }
 }
 for(let e=0;e<E.length;e++)for(let f=0;f<2;f++){let j=E[e][1-f],sg=s>>j&1?1:-1;line([[map(0,e,f),sg],[map(1,e,f),-sg]],0);}
 return {eq,rhs};
}
function mcCert(eq,rhs,bd,z){
 let y=yInts(z);
 let low=Array(eq[0].length).fill(0n),up=0n,N=48;
 let idx=eq.map((r,i)=>i).filter(i=>rhs[i]===1&&eq[i].slice(0,24).every(x=>x===0)&&eq[i].slice(24,48).some(x=>x>1)&&eq[i].slice(48).every(x=>x===0));
 if(idx.length!==bd.filter(t=>t.length).length)throw Error('bud');
 let budgets=Object.fromEntries(idx.map((i,k)=>[i,bd.filter(t=>t.length)[k]]));
 for(let i=0;i<eq.length;i++)if(y[i]){
 up+=y[i]*BigInt(Math.round(rhs[i]*1e12));
 if(budgets[i]){for(let [j,e] of budgets[i])low[j+24]+=y[i]*1000000000000000000n/BigInt(586000-2000*e);}
 else for(let j=0;j<eq[i].length;j++)low[j]+=y[i]*BigInt(Math.round(eq[i][j]*1e12));
 }
 let L=low.reduce((s,v)=>s+(v<0n?v:0n),0n);if(L<=up)throw Error('bad mc Farkas '+L+' '+up);return {margin:String(L-up),y:y.map(String)};}

const floorsStable=Object.fromEntries(['1,7','1,9','5,7','5,9','2,3','2,11','3,8','8,11'].map(k=>[k,195000]));
const floorsWeak={'0,4':242600,'0,6':242600,'4,10':242600,'6,10':242600};
function applyFloor(W,floor){E.forEach((e,i)=>W[0][i]=Math.max(W[0][i],floor[e.join(',')]??0));}
function pureMixedPair(){
 let stat=[0,0,0,0,0,0],mn1=null,mn2=null;
 const ls={};for(let [i,s] of [[0,916],[0,980],[10,901],[10,917]])ls[i+","+s]=budget(s,[i],[E.map(()=>0),E.map(()=>586000)]);
 for(let O of Os.filter(x=>(x&129)===129&&!(x&mn)))for(let P of Os.filter(x=>(x&1032)===1032&&!(x&mp))){
 let D=star(O&P);
 for(let s of cand)if(!((O&~P)&~s)&&!((P&~O)&s)&&!ldl(matrix(s,D))[0]){
 stat[0]++;
 for(let v of [916,980])for(let w of [901,917]){
 let W=start(O,P,[ls["0,"+v],ls["10,"+w]]),X=initlaw(O),Y=initlaw(P);stat[1]++;applyFloor(W,floorsStable);
 if(!both(W,X,Y,O,P,s,20,129,1032))continue;stat[2]++;
 if(ldl(actualcut(v,[0],W))[0]||ldl(actualcut(w,[10],W))[0]||ldl(actualcut(s,D,W))[0])continue;stat[3]++;
 let bd=[budget(v,[0],W),budget(w,[10],W),budget(s,D,W)],q={O,P,R:129,S:1032,s,X,Y,W},{eq,rhs}=LP(q,bd),f=phase(eq,rhs);
 if(f.val< -1e-8){let b=BigInt(cert(eq,rhs,bd,f).margin);if(mn1===null||b<mn1)mn1=b;continue;}
 stat[4]++;
 applyFloor(W,floorsWeak);
 if(!both(W,X,Y,O,P,s,20,129,1032)||ldl(actualcut(v,[0],W))[0]||ldl(actualcut(w,[10],W))[0]||ldl(actualcut(s,D,W))[0])continue;
 bd=[budget(v,[0],W),budget(w,[10],W),budget(s,D,W)];({eq,rhs}=mc(q,bd));f=phase(eq,rhs);let d=BigInt(mcCert(eq,rhs,bd,f).margin);if(mn2===null||d<mn2)mn2=d;stat[5]++;
 }}}
 assertOK(stat.join(",")==="320,1280,232,219,7,7");text({twoMixed:stat,linearMin:mn1?.toString(),mixedMin:mn2?.toString()});
}
function sameInterior(){
 let stat=[0,0,0],mn1=null,C0=1025;
 for(let O of Os.filter(x=>x&1&&x&640&&!(x&(mn|1024))))for(let P of Os.filter(x=>x&1024&&x&2056&&!(x&(mp|1))))for(let s of [916,980])for(let z of [901,917])for(let v of [901,917,981]){
 if(((O&~C0)&~s)||((C0&~O)&s)||((C0&~P)&~z)||((P&~C0)&z)||((O&~P)&~v)||((P&~O)&v))continue;
 let W=start(O,P,[]),HW=start(C0,0,[]);W[0]=W[0].map((e,i)=>Math.max(e,HW[0][i]));applyFloor(W,floorsStable);applyFloor(W,floorsWeak);
 let X=initlaw(O),Y=initlaw(C0),Z=initlaw(P),good=true;stat[0]++;
 for(let k=0;k<12;k++)if(!pairBase(W,X,Y,O,C0,s,2)||!pairBase(W,Y,Z,C0,P,z,2)||!pairBase(W,X,Z,O,P,v,2)){good=false;break;}
 if(!good)continue;stat[1]++;
 let q={O,P,s,z,v,X,Y,Z,W,middle:C0},bd=[budget(s,[0],W),budget(z,[10],W),budget(v,[],W)],{eq,rhs}=LP3(q,bd),pr=phase(eq,rhs);
 let d=BigInt(cert3(eq,rhs,bd,pr).margin);if(mn1===null||d<mn1)mn1=d;stat[2]++;
 }
 assertOK(stat.join(",")==="1728,548,548");text({sameInterior:stat,linearMin:mn1?.toString()});
}



geometry();
opposite();pure();triple();pureMixedPair();sameInterior();
if(record) {fs.writeFileSync(certfile,zlib.gzipSync(JSON.stringify(frozen)+"\n",{level:9}));console.log("recorded",frozen.length);}
else if(cursor!==frozen.length)throw Error("extra unused certificates");

function geometry(){
 const A0=[0,10], B0=[4,6], U=[...A0,...B0], pos=[2,7,8,9], neg=[1,3,5,11];
 const R=[10,2,1,7,6,8,4,3,5,11,0,9], S=[4,3,9,1,0,11,10,8,7,2,6,5],
 T=[0,1,2,11,4,5,6,9,8,7,10,3];
 for(const f of [R,S,T]){assertOK(new Set(f).size===12);for(const [i,j] of E)assertOK(g[f[i]]>>f[j]&1);}
 const masks=Array.from({length:2048},(_,i)=>i);
 assertOK(masks.filter(s=>!ldl(matrix(s))[0]).join()===[374,...cand].join());
 const bad=cand.map(s=>U.filter(i=>!ldl(matrix(s,[i]))[0]).sort((x,y)=>x-y));
 const actual=cand.map(s=>Array.from({length:12},(_,i)=>i).filter(i=>!ldl(matrix(s,[i]))[0]));
 assertOK(JSON.stringify(bad)===JSON.stringify(actual));
 assertOK(JSON.stringify(actual)===JSON.stringify([[4,10],[0,6],[0,4,6,10],[0,6],[0,6],[4,10],[4,10]]));
 for(const s of cand){
   assertOK(pos.every(i=>s>>i&1)&&neg.every(i=>!(s>>i&1)));
   for(const [i,j] of [A0,B0]){
     assertOK(!(!(s>>i&1)&&(s>>j&1)));
     assertOK(ldl(matrix(s,[i,j]))[0]);
   }
 }
 // Null direction on physical cap of cut 374, x_i=sign_i * (sqrt(2) at weak, 1 elsewhere).
 // Each weak site has 2 weak and 2 stable cut neighbors; each stable has 1 weak and 2 stable.
 let v=0,w=0;
 for(let i=0;i<12;i++){
    assertOK(ldl(matrix(374,[i]))[0]);
    const a=U.includes(i),s=374>>i&1?1:-1,h=N[i].filter(j=>(374>>i^374>>j)&1);
    assertOK(h.filter(j=>U.includes(j)).length===(a?2:1)&&h.filter(j=>!U.includes(j)).length===2);
    if(a)w+=s;else v+=s;
 }
 assertOK(v===0&&w===0);
 // A zero may have no omitted active signs inconsistent with the exact patterns.
 const reduced=(i)=>[...new Set(cand.filter(s=>!ldl(matrix(s,[i]))[0]).map(s=>s&~(1<<i)))].sort((a,b)=>a-b).join();
 assertOK(reduced(0)==="916,980"&&reduced(10)==="901,917");
 const B1=[[1,7],[1,9],[5,7],[5,9]], B2=[[2,3],[2,11],[3,8],[8,11]];
 let count=0;
 for(const [ed,allow] of [[B1,[0,6]],[B2,[4,10]]])for(const [i,j] of ed)for(const s of cand)for(const d of U)if(!allow.includes(d)){
    const entries={};if((s>>i^s>>j)&1)entries[i*12+j]=195n;
    // matrix has scale 500: use twice that matrix and set selected crossing entry to 195/1000.
    const C=matrix(s,[d]).map(r=>r.map(x=>2n*x));
    const V=Array.from({length:12},(_,i)=>i).filter(i=>i!==d),p=V.pop();
    if(i!==d&&j!==d&&((s>>i^s>>j)&1)){
       const L=(r,t)=>((r===i&&t===j)||(r===j&&t===i))?-391n:0n;
       for(let x=0;x<V.length;x++)for(let y=0;y<V.length;y++)C[x][y]+=L(V[x],V[y])-L(V[x],p)-L(p,V[y]);
    }
    assertOK(ldl(C)[0]);count++;
 }
 assertOK(count===112);
 console.log("PASS exact Type 1 geometry and both groups of certified one-edge caps",count);
}

