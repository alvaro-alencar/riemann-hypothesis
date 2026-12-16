"use strict";
function run(){
 const q=(a,b=1n)=>[BigInt(a),BigInt(b)], add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]], neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>[a[0]*b[0],a[1]*b[1]], le=(a,b)=>a[0]*b[1]<=b[0]*a[1], lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
 const ck=(v,s)=>{if(!v)throw Error(s)}, one=q(1), two=q(2);
 let budgets=0, synthetic=0, physical=0, masks=0, marks=0;
 for(let m=2;m<=8;m++){
  const B=4n*((1n<<BigInt(2*m))-1n), sig=q(1,16n*BigInt(m)*B), k=mul(q(3),sig);
  for(let i=0;i<=40;i++){
   const c=sub(q(1,m),q(i,40*2*m*(2*m+1)));
   for(let j=0;j<=10;j++){
    const u=add(c,mul(q(j,10),sub(one,c)));
    for(let h=0;h<=10;h++){
     const s=add(u,mul(q(h,10),sub(one,u))),v=sub(s,u);
     const e1=add(sub(s,k),mul(two,sig));
     const e2=add(add(s,mul(q(1,B),add(sub(sub(two,s),mul(q(2*m+1,2),u)),k))),mul(sub(two,q(2,B)),sig));
     const e3=add(sub(s,mul(q(1,2),u)),mul(two,sig));
     ck(le(e1,sub(one,sig)),"e1");ck(le(e2,add(sub(one,mul(two,sig)),mul(sig,q(1,B)))),"e2");
     ck(le(e3,add(sub(one,mul(q(1,2),c)),mul(two,sig)))&&lt(e3,one),"e3");
     ck(lt(add(add(mul(q(5),u),mul(q(3),v)),mul(q(6),sig)),q(6))&&lt(sig,c),"domain");
     budgets++;
    }
   }
  }
 }
 let state=1234567;const rand=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n};
 const bin=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
 const sqrt=x=>{let a=0n,b=x+1n;while(b-a>1n){let c=(a+b)>>1n;if(c*c<=x)a=c;else b=c}return a};
 const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199];
 for(let m=2;m<=6;m++){
  for(let z=0;z<200;z++){
   const w=Array.from({length:2*m},()=>1n+BigInt(rand(60)));
   const T=w.reduce((a,b)=>a+b,0n);let A=0n,count=0n,S=0n;
   for(let mask=0;mask<1<<(2*m);mask++){
    let d=0n,bits=0;for(let i=0;i<2*m;i++)if(mask&(1<<i)){d+=w[i];bits++}
    if(2n*d<T)A+=(bits%2?-1n:1n)*(T-2n*d);
    if(bits===m&&2n*d<=T){count++;S+=d;marks+=m}
    masks++;
   }
   if(A<0n)A=-A;
   ck(2n*count>=bin(2*m,m),"half count");
   ck(BigInt(2*m-1)*A<=2n*S,"synthetic witness");
   synthetic++;
  }
 }
 for(let m=2;m<=5;m++){
  for(let z=0;z<100;z++){
   const pool=primes.slice(),p=[];for(let i=0;i<2*m;i++)p.push(BigInt(pool.splice(rand(pool.length),1)[0]));
   const t=p.reduce((a,b)=>a*b,1n),n=sqrt(t);let num=1n,den=1n,prod=1n,count=0n;
   for(let mask=0;mask<1<<(2*m);mask++){
    let d=1n,bits=0;for(let i=0;i<2*m;i++)if(mask&(1<<i)){d*=p[i];bits++}
    if(d<=n){if(bits%2){num*=d*d;den*=t}else{num*=t;den*=d*d}}
    if(bits===m&&d<=n){count++;prod*=d;for(let i=0;i<2*m;i++)if(mask&(1<<i))ck((d/p[i])*p[i]<=n+1n,"physical cutoff");marks+=m}
    masks++;
   }
   ck(2n*count===bin(2*m,m),"physical half");
   if(num<den)[num,den]=[den,num];
   const power=BigInt(2*m-1);ck(num**power<=den**power*prod**2n,"physical log bound");
   physical++;
  }
 }
 return {budgets,synthetic,physical,masks,marks};
}
console.log(JSON.stringify(run()));
