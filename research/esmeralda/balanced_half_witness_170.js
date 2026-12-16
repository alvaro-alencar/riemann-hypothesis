"use strict";
function run(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a};
 const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return [a/g,b/g]};
 const add=([a,b],[c,d])=>f(a*d+b*c,b*d),sub=([a,b],[c,d])=>f(a*d-b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d),div=([a,b],[c,d])=>f(a*d,b*c),cmp=([a,b],[c,d])=>a*d-b*c;
 const bin=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
 let budgets=0, weights=0, subsetTerms=0, physical=0, physicalTerms=0;
 for(let m=2;m<=8;m++){
  const B=f(4n*((1n<<BigInt(2*m))-1n)),s=div(f(1),mul(f(16*m),B)),k=mul(f(3),s);
  const cap=div(s,f(4*m*m));
  for(let i=0;i<=1000;i++){
   const e=mul(cap,f(i,1000)),c=sub(f(1,m),e),u=add(f(1,m),mul(f(2*m),e)),v=mul(f(m-1),u);
   const e1=add(sub(add(v,u),k),mul(f(2),s));
   const e2=add(add(v,u),add(div(add(sub(f(2),mul(f(4*m+1,2),u)),k),B),mul(sub(f(2),div(f(2),B)),s)));
   const e3=add(add(v,div(u,f(2))),mul(f(2),s));
   assert(cmp(e1,sub(f(1),div(s,f(2))))<=0n,"e1");
   assert(cmp(e2,sub(f(1),mul(f(5),s)))<0n,"e2");
   assert(cmp(e3,sub(f(1),div(f(1),f(4*m))))<0n,"e3");
   assert(cmp(add(add(mul(f(5),u),mul(f(3),v)),mul(f(6),s)),f(6))<0n,"GR domain");
   assert(cmp(c,s)>0n,"roughness");
   assert(cmp(u,add(f(1,m),mul(f(2*m-1),e)))>=0n,"band");
   budgets++;
  }
  assert(BigInt(2*m-1)*2n*bin(2*m-2,m-1)===BigInt(m)*bin(2*m,m),"multiplicity");
 }
 let seed=170;const next=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 for(let m=2;m<=6;m++)for(let j=0;j<400;j++){
  const a=Array.from({length:2*m},()=>1+next()%40),T=a.reduce((x,y)=>x+y,0),K=2n*bin(2*m-2,m-1);
  let A=0,sumMarked=0,marks=0;
  for(let mask=0;mask<(1<<(2*m));mask++){
   let sum=0,k=0;for(let i=0;i<a.length;i++)if(mask&(1<<i)){sum+=a[i];k++}
   A+=(k%2?-1:1)*Math.max(0,T-2*sum);subsetTerms++;
   if(k===m){sumMarked+=sum;marks+=m}
  }
  assert(BigInt(Math.abs(A))<=K*BigInt(Math.min(...a)),"chain bound");
  assert((2*m-1)*Math.abs(A)<=sumMarked,"weighted witnesses");
  assert(BigInt(marks)===BigInt(m)*bin(2*m,m),"mark count");weights++;
 }
 const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71].map(BigInt);
 for(let m=2;m<=5;m++)for(let j=0;j<100;j++){
  const pool=[...primes],ps=[];for(let i=0;i<2*m;i++)ps.push(pool.splice(next()%pool.length,1)[0]);
  const t=ps.reduce((a,b)=>a*b,1n),pmin=ps.reduce((a,b)=>a<b?a:b),K=2n*bin(2*m-2,m-1);
  let num=1n,den=1n,marks=0,prodMarked=1n;
  for(let mask=0;mask<(1<<(2*m));mask++){
   let d=1n,k=0;for(let i=0;i<ps.length;i++)if(mask&(1<<i)){d*=ps[i];k++}
   if(d*d<t){if(k%2){num*=d*d;den*=t}else{num*=t;den*=d*d} const g=gcd(num,den);num/=g;den/=g;physicalTerms++}
   if(k===m){marks+=m;prodMarked*=d}
  }
  const hi=num>den?num:den,lo=num>den?den:num;
  assert(hi<=lo*pmin**K,"physical chain");
  assert(hi**BigInt(2*m-1)<=lo**BigInt(2*m-1)*prodMarked,"physical multiplicity");
  assert(BigInt(marks)===BigInt(m)*bin(2*m,m),"physical marks");physical++;
 }
 return {budgets,weights,subsetTerms,physical,physicalTerms};
}
console.log(JSON.stringify(run()));
