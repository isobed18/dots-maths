const fs=require('node:fs');
const graph=[242,773,1162,788,1033,1793,1793,773,234,234,116],n=11,sc=1000000;
const I=Array.from({length:n},(_,i)=>i), N=graph.map(mask=>I.filter(i=>mask>>i&1)), E=I.flatMap(i=>N[i].filter(j=>j>i).map(j=>[i,j]));
const en=N.map((ns,i)=>ns.map(j=>[j,E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))]));
const defaultW=[E.map(()=>0),E.map(([i,j])=>i===2&&j===7?250000:586000)];
const ALL=2047, idx=Array.from({length:n},()=>Array(n).fill(-1));
E.forEach(([i,j],k)=>idx[i][j]=idx[j][i]=k);

function ldl(Mat){let M=Mat.map(r=>r.slice()),p=1n;for(let j=0;j<M.length;j++){let d=M[j][j];if(d<=0n)return [false,j,String(d)];for(let r=j+1;r<M.length;r++)for(let c=r;c<M.length;c++){let u=(M[r][c]*d-M[r][j]*M[c][j]);if(u%p!==0n)throw Error('bareiss');M[c][r]=M[r][c]=u/p;}p=d;}return [true];}
const bits=m=>I.filter(i=>m>>i&1);
function energy(s,o,W){
 const A=I.map(i=>I.map(j=>i===j?2000000n:idx[i][j]<0?0n:BigInt(W[(s>>i^s>>j)&1][idx[i][j]]))),u=I.filter(i=>!(o>>i&1)),r=u.pop();
 return ldl(u.map(i=>u.map(j=>A[i][j]-A[i][r]-A[r][j]+A[r][r])))[0];
}
const masks=Array.from({length:1024},(_,i)=>i).filter(s=>!energy(s,0,defaultW));

const assert=(v,t)=>{if(!v)throw Error(t);};
assert(masks.length===37,"cut count");
const cut=masks.map(s=>s>>8&1?s:s^ALL);
assert(cut.every(s=>(s>>8&1)&&(s>>9&1)&&energy(s,1<<8,defaultW)&&energy(s,1<<9,defaultW)),"stable orientation");
const entry=cut.filter(s=>s>>7&1);
assert(entry.every(s=>(s&769)===769),"7 increasing initial signs");
const c2=entry.filter(s=>!(s>>2&1)).sort((a,b)=>a-b);
assert(JSON.stringify(c2)==="[1921,1929,1937]"&&c2.every(s=>!(s&98)&&(s>>10&1)),"7 increasing constrained signs");
console.log("PASS 37 cuts, strict stable 8/9, vertex-7 ordering masks");

if(process.argv.includes("--finish")){
 const rows=JSON.parse(fs.readFileSync("final-shelf.json","utf8"));assert(rows.length===26,"shelf count");
 const need=[];
 for(const [i,[T,[W,X],S]] of rows.entries()){
   if(T.length===3){need.push(rows[i]);continue;}
   let closed=false;
   for(const [o,g] of T)if(!(g&(g-1))){
    const u=o&~g;
    if(cut.every(s=>!(s&u)||(s&u)===u||energy(s,g,defaultW)||energy(s,g,W))){closed=true;break;}
   }
   if(closed)continue;
   assert(i===0&&JSON.stringify(T)==="[[10,10],[96,96]]","unrecognized pair");
   assert(JSON.stringify(S.map(x=>x.slice(0,3)))==="[[0,1,[1803]]]","normalized row chart");
   const s=1803, v=I.map(j=>s>>j&1?1:-1),c=I.map(()=>0);
   const rows0=[[0,1,1],[1,1,5],[2,-1,2],[3,1,3],[4,-1,1],[7,1,1],[10,1,3]];
   for(const [i,sign,mult] of rows0){
    assert(!(T[sign===1?1:0][1]>>i&1),"required exact contact");
    c[i]+=mult*sign*2*sc*v[i];
    for(const [j,e] of en[i])c[j]+=mult*sign*v[j]*W[sign*v[j]===1?0:1][e];
   }
   assert(Math.min(...c.filter((_,i)=>v[i]>0))+Math.min(...c.filter((_,i)=>v[i]<0))===743909,"homogeneous contact sum");
 }
 assert(need.length===3,"triple count");
 fs.writeFileSync("triples.json",JSON.stringify(need));
 console.log("PASS 22 principal closures, one homogeneous linear exclusion, three triple families");
}
