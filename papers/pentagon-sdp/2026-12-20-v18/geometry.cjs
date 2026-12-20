const G=[114,1541,2186,788,3081,3201,1793,804,2248,202,114,308],N=12;
const E=Array.from({length:N},(_,i)=>Array.from({length:i},(_,j)=>[j,i]).filter(([j])=>G[i]>>j&1)).flat();
const B=(F,d=-1)=>{const D=Array.isArray(d)?d:[d];const u=Array.from({length:N},(_,i)=>i).filter(i=>!D.includes(i)),t=u.pop();return u.map(i=>u.map(j=>F[i][j]-F[i][t]-F[t][j]+F[t][t]));};
const pd=(H)=>{const A=H.map(x=>x.slice()); let prev=1n; for(let i=0;i<A.length;i++){let p=A[i][i];if(p<=0n)return false;for(let j=i+1;j<A.length;j++)for(let k=j;k<A.length;k++){const v=p*A[j][k]-A[i][j]*A[i][k];if(v%prev!==0n)throw Error("Bareiss");A[j][k]=A[k][j]=v/prev;};prev=p;} return true;};
const cut=(m,c=293n,d=500n)=>{const F=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?2n*d:0n));for(const [i,j]of E)if((m>>i^m>>j)&1)F[i][j]=F[j][i]=c;return F;};
const scale=1000n, U=586, cuts=[374,820,821,822,884,886,1797,1813,1829,1844,1845,3845];
function pbox(s,d,lo,hi){const M=cut(0,0n,scale);for(let k=0;k<E.length;k++){const [i,j]=E[k];M[i][j]=M[j][i]=BigInt(((s>>i^s>>j)&1)?hi[k]:lo[k]);}return pd(B(M,d));}
function proposal(s,d,L=E.map(()=>0),H=E.map(()=>U)){
 const lo=L.slice(),hi=H.slice();if(pbox(s,d,lo,hi))return null;
 for(let k=0;k<E.length;k++){
  const[i,j]=E[k];if(i===d||j===d)continue; let l=lo[k],h=hi[k];
  if((s>>i^s>>j)&1){let u=hi.slice();u[k]=l;if(!pbox(s,d,lo,u))continue;while(h-l>1){let r=(h+l)>>1;u[k]=r;if(pbox(s,d,lo,u))l=r;else h=r;}lo[k]=l;}
  else {let u=lo.slice();u[k]=h;if(!pbox(s,d,u,hi))continue;while(h-l>1){let r=(h+l)>>1;u[k]=r;if(pbox(s,d,u,hi))h=r;else l=r;}hi[k]=h;}
  if(pbox(s,d,lo,hi))return null;
 }return [lo,hi];
}
const check=(x,h)=>{if(!x)throw Error(h);};
const identical=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const box=[E.map(()=>0),E.map(()=>U)];
function structure(){
 const adv=Array.from({length:2048},(_,i)=>i).filter(s=>!pbox(s,-1,...box)).map(s=>s&4?s:4095^s).sort((a,b)=>a-b);
 check(identical(adv,cuts),"full cut set");
 check(cuts.every(t=>(t&396)===260),"global stable orientation");
 check(G.every((g,i)=>E.filter(e=>e.includes(i)).length===4&&!(g>>i&1)&&G.every((w,j)=>((w>>i)&1)===((g>>j)&1))),"simple degree four");
 for (const [u,v] of E)check((G[u]&G[v])===0,"triangle-free");
 check(1414n*1414n<2000000n,"rational overcap");
 const weak=[[9],[0,1,6,10],[0,10],[1,6],[1,6],[1,6,9],[4,5,11],[4,5],[4,5],[0,10],[0,4,5,10],[11]];
 const pairs=[];
 cuts.forEach((s,i)=>{
  const q=G.map((_,j)=>j).filter(j=>!pbox(s,j,...box));check(identical(q,weak[i]),"deletion set");
  for(let u=0;u<N;u++)for(let v=u+1;v<N;v++)if(!pbox(s,[u,v],...box))pairs.push([s,u,v]);
  check((s&1025)!==1025||(s&66)!==66,"opposite strict positive signs");
 });
 check(identical(pairs,[[820,0,10],[821,0,10],[1844,0,10],[1845,0,10]]),"double deletions");
 for (const [t,i,j] of pairs)for(const [u,v] of E)if(![i,j].includes(u)&&![i,j].includes(v))
  check(((t>>u^t>>v)&1)===((3275>>u^3275>>v)&1),"central cut projection");
 const perms=[[0,4,3,2,1,6,5,8,7,11,10,9],[10,1,2,3,4,5,6,7,8,9,0,11],[0,6,8,3,4,5,1,7,2,9,10,11]];
 for(const p of perms)for(let u=0;u<N;u++)for(let v=0;v<N;v++)check(((G[u]>>v)&1)===((G[p[u]]>>p[v])&1),"automorphism");
 check(identical(cuts.filter(t=>!pbox(t,9,...box)),[374,886]),"tail chart labels");
 for(const t of [374,886])for(const [u,v] of [[1,2],[6,8]]){
   check(((t>>u^t>>v)&1)===0,"tail within-side edge");
   const lo=E.map(([i,j])=>i===u&&j===v?111:0);
   check(pbox(t,9,lo,box[1]),"tail cap");
 }
 const W=1025|66, s0=820&~W;
 const mirror=(t)=>{let u=0;perms[0].forEach((v,w)=>{if(t>>v&1)u|=1<<w;});return u&4?u:4095^u;};
 for (const t of cuts) {
  if([1,6].some(i=>!pbox(t,i,...box)))check((t&~W)===s0,"leaf exterior signs");
  if([0,10].some(i=>!pbox(t,i,...box)))check((t&~W)===s0||(mirror(t)&~W)===s0,"central exterior signs");
 }
 check(identical(cuts.filter(t=>(t&~W)===s0),[820,821,822,884,886,1844,1845]),"square oriented cuts");
 for(const t of cuts.filter(t=>(t&~W)===s0))check(!(t&1025)||!(t&66),"square shore sign");

 const bad=cuts.flatMap(s=>[-1,0,1,4,5,6,9,10,11].filter(d=>!pbox(s,d,E.map(()=>0),E.map(()=>U))).map(d=>[s,d]));
 const choices=bad.map(([s,d])=>[s,d,proposal(s,d)]);
 const clash=[];for(let i=0;i<choices.length;i++)for(let j=i+1;j<choices.length;j++){
  let [s,d,[l,u]]=choices[i],[t,e,[p,q]]=choices[j];
  const lo=l.map((x,k)=>Math.max(x,p[k])),hi=u.map((x,k)=>Math.min(x,q[k]));
  if(lo.some((x,k)=>x>hi[k])||pbox(s,d,lo,hi)||pbox(t,e,lo,hi)){clash.push([[s,d],[t,e],"direct"]); continue;}
  let bad=false; for(let k=0;k<3;k++){
    const a=proposal(s,d,lo,hi);if(!a){bad=true;break;}const b=proposal(t,e,a[0],a[1]);if(!b){bad=true;break;}lo.splice(0,lo.length,...b[0]);hi.splice(0,hi.length,...b[1]);
  }
  if(bad)clash.push([[s,d],[t,e],"prop"]);
 }
 const Q={};for(const s of cuts){Q[s]=choices.filter(x=>x[0]===s&&x[1]>=0).map(x=>x[1]);}
 check(choices.length===40&&clash.length===386,"chart census");
 const allowed=[1025|66,1025|16|32,66|512,16|32|2048];
 const isClash=(a,b)=>clash.some(([x,y])=>identical([x,y],[a,b])||identical([x,y],[b,a]));
 // A subset of possible unstable deletions has one compatible chart per vertex.
 // Enumerate cliques of compatible distinct-deletion charts, including all subsets.
 const maximal=(used, left, bits)=>{
   check(allowed.some(t=>(bits&~t)===0),"unstable chart subset");
   for(let i=0;i<left.length;i++){
    const a=left[i];maximal([...used,a],left.slice(i+1).filter(b=>a[1]!==b[1]&&!isClash(a,b)),bits|(1<<a[1]));
   }
 };
 maximal([],choices.filter(x=>x[1]>=0).map(x=>x.slice(0,2)),0);
 return [choices,clash,Q];
}
module.exports={structure,B,pd,cut,pbox,G,E}; if(require.main===module)console.log(JSON.stringify(structure()));
