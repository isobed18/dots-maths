'use strict';
const assert=require('node:assert/strict');
const Q=[1,2,3,4,5,6,7,8,9,10], G=[242,1797,234,788,1033,1797,1797,1797,234,234,242];
const B=[1,5,6,7],C=[2,8,9],a=586,delta=242,T=3965;
const capNum=2*(4*293-2*500)*500+3*293*(5*293-2*500);
const capDen=293*500;
assert(capNum*1000<T*capDen);
const pd=(M,I)=>{const h=I.at(-1),P=I.slice(0,-1).map(i=>I.slice(0,-1).map(j=>BigInt(M[i][j]-M[i][h]-M[h][j]+M[h][h])));let d=1n;
for(let i=0;i<P.length;i++){const p=P[i][i];if(p<=0n)return false;for(let j=i+1;j<P.length;j++)for(let k=j;k<P.length;k++){const z=p*P[j][k]-P[j][i]*P[i][k];assert(z%d===0n);P[k][j]=P[j][k]=z/d;}d=p;}return true;};
for(const full of [false,true]){const I=full?[0,...Q]:Q, E=I.flatMap(i=>I.filter(j=>j>i && (G[i]>>j&1)).map(j=>[i,j]));
const stats=[0,0,0],bad=[];
for(let m=0;m<2048;m++){if((m>>10&1)||Boolean(m&1)!==full)continue;
 const M=Array.from({length:11},(_,i)=>Array.from({length:11},(_,j)=>i===j?2000:0)), W=[];
 for(const [i,j] of E){const cross=(m>>i^m>>j)&1;
  M[i][j]=M[j][i]=cross?a:(i===3||j===3)?delta:0;
  if(cross&&(B.includes(i)&&C.includes(j)||C.includes(i)&&B.includes(j)))W.push([i,j]);
 }
 if(pd(M,I)){stats[0]++;continue;}
 let fail=0;const check=()=>{stats[1]++;if(!pd(M,I))++stats[2],++fail;};
 if(W.length*a<=T)check();
 else{for(const [i,j] of W)M[i][j]=M[j][i]=0;
 const k=Math.floor(T/a),r=T%a;
 function rec(j,left){if(!left){if(!r)check();else for(const [u,v] of W)if(!M[u][v]){M[u][v]=M[v][u]=r;check();M[u][v]=M[v][u]=0;}return;}
 for(let i=j;i+left<=W.length;i++){const [u,v]=W[i];M[u][v]=M[v][u]=a;rec(i+1,left-1);M[u][v]=M[v][u]=0;}}
 rec(0,k);}
 if(fail)bad.push([m,fail]);
}
assert(JSON.stringify(stats)===(full?'[448,53760,0]':'[468,51072,0]')&&bad.length===0);console.log(full?'opposite A signs':'A0-deleted',stats,'PASS');
}
