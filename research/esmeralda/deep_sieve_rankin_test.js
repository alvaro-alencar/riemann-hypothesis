"use strict";
function run(){
 const primes=[2,3,5,7,11,13,17,19], out={configurations:0,weights:0,quadratic:0,indicators:0,rankin:0,witnesses:0,diagnostic:[]};
 function check(b){if(!b)throw Error("assertion failed");}
 for(let k=1;k<=primes.length;k++){
  const ps=primes.slice(0,k).map(BigInt), P=ps.reduce((a,b)=>a*b,1n), F=ps.reduce((a,b)=>a*(b-1n),1n), N=1<<k;
  const d=[],phi=[],mu=[];
  for(let s=0;s<N;s++){let a=1n,b=1n,c=1n;for(let i=0;i<k;i++)if(s&(1<<i)){a*=ps[i];b*=ps[i]-1n;c=-c;}d.push(a);phi.push(b);mu.push(c);}
  for(const D of [...new Set([1n,ps[k-1],ps[k-1]**2n,P/2n,P])].filter(x=>x>=1n)){
   const good=d.map((a,i)=>a<=D?i:-1).filter(i=>i>=0), G=good.reduce((a,i)=>a+F/phi[i],0n), tail= P-G; // total numerator = product p
   check(d.reduce((a,_,i)=>a+F/phi[i],0n)===P);
   const tilt=d.reduce((a,x,i)=>a+x*F/phi[i],0n);
   check(tail>=0n && D*tail<=tilt);out.rankin++;
   const weights=Array(N).fill(0n);
   for(const i of good){let g=0n;for(let j=0;j<N;j++)if(!(i&j)&&d[j]*d[i]<=D)g+=F/phi[j];check(g%phi[i]===0n);weights[i]=mu[i]*d[i]*(g/phi[i]);check(weights[i]>=-G&&weights[i]<=G);out.weights++;}
   check(weights[0]===G);
   let Q=0n;for(const i of good)for(const j of good)Q+=weights[i]*weights[j]*(P/d[i|j]);
   check(Q===F*P*G);out.quadratic++;
   for(let s=0;s<N;s++){let v=0n;for(const i of good)if((s&i)===i)v+=weights[i];check(s!==0||v===G);check(v*v>=(s===0?G*G:0n));out.indicators++;}
   out.configurations++;
   if(k===8)out.diagnostic.push([String(D),Number(G)/Number(P),Number(F*P)/Number(G*G)]);
  }
 }
 // Exact divisor-witness check for squarefree t, using synthetic integer cut T.
 const max=150000, spf=new Int32Array(max+1);
 for(let i=2;i<=max;i++)if(!spf[i])for(let j=i;j<=max;j+=i)if(!spf[j])spf[j]=i;
 for(let t=2;t<=max;t++){let x=t,small=[],sf=true;while(x>1){let p=spf[x];x/=p;if(x%p===0){sf=false;break;}if(p<=47)small.push(p);}
  if(!sf)continue;let T=1000,Y=47,d=small.reduce((a,b)=>a*b,1);if(d<=T)continue;
  let f=1;for(const p of small){f*=p;if(f*Y>T)break;}check(T<f*Y&&f<=T&&t%f===0);out.witnesses++;
 }
 return out;
}
console.log(JSON.stringify(run()));
