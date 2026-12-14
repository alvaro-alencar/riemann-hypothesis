'use strict';
const assert=(x,m)=>{if(!x)throw Error(m);};
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d!==0);
const ps=Array.from({length:500},(_,i)=>i+2).filter(prime);
function A(f){
 let ds=[[1n,1]],t=1n;
 for(const [p,e] of f){let z=1n;const old=ds;ds=[];
  for(let k=0;k<=e;k++){for(const [d,s] of old)ds.push([d*z,s*(k%2?-1:1)]);if(k<e)z*=BigInt(p);}
  t*=z;
 }
 let N=1n,D=1n;
 for(const [d,s] of ds)if(d*d<t){if(s===1){N*=t;D*=d*d;}else{D*=t;N*=d*d;}}
 return [N,D];
}
function correction(a,p,q){
 const f=[...a.map(([r,h])=>[r,2*h]),[p,1],[q,1]];
 const [N,D]=A(f),[B,C]=A([[p,1],[q,1]]);
 return [N*C,D*B];
}
function predicted(a,p,q){
 let shifts=[[1n,1n,1]];
 for(const [r,h] of a){const out=[];
  for(const [N,D,c] of shifts)for(let k=0;k<=2*h;k++){
   const j=2*h-2*k,z=BigInt(r)**BigInt(Math.abs(j));
   out.push([N*(j>=0?z:1n),D*(j<0?z:1n),c*(k%2?-1:1)]);
  }shifts=out;
 }
 let N=1n,D=1n;
 for(let [u,v,c] of shifts){if(u<v)[u,v]=[v,u];
  u*=BigInt(p);v*=BigInt(q);
  if(u>v){if(c===1){N*=v;D*=u;}else{N*=u;D*=v;}}
 }return [N,D];
}
function run(){
 let checks=0,zero=0,negative=0;
 const small=ps.filter(p=>p<=17),as=[];
 for(const r of small){as.push([[r,1]],[[r,2]]);for(const s of small)if(s>r)as.push([[r,1],[s,1]]);}
 for(const a of as){
  const av=a.reduce((v,[r,h])=>v*r**h,1);
  for(const p of ps.filter(p=>p<=100))for(const q of ps){
   if(q<=p||p*q<av*av||a.some(([r])=>r===p||r===q))continue;
   const [N,D]=correction(a,p,q),[U,V]=predicted(a,p,q);
   assert(N*V===D*U,'identity');assert(N<=D,'sign');checks++;
   if(N===D)zero++;else negative++;
  }
 }
 const a=[[11,1],[13,1],[17,1]],p=2503;
 assert(prime(p),'p');
 let witness=null;
 for(let q=160*p;q<=180*p;q++)if(prime(q)){
  const [N,D]=correction(a,p,q),[U,V]=predicted(a,p,q);
  assert(N*V===D*U,'witness identity');
  if(N>D){let u=U,v=V;while(v){const r=u%v;u=v;v=r;}witness={a:2431,p,q,ratioNumerator:String(U/u),ratioDenominator:String(V/u)};break;}
 }
 assert(witness,'positive witness');
 return {checks,zero,negative,witness};
}
console.log(JSON.stringify(run(),null,2));
