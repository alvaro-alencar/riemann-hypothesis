"use strict";
function run(){
 const ok=(b,m)=>{if(!b)throw Error(m)};
 function intervals(h,u){let z=[[-Infinity,-h*u]];for(let i=h;i>-h;i-=2)z.push([(i-1)*u,i*u]);return z}
 let configurations=0,hingeChecks=0,zero=0,positiveLength=0;
 for(let h=1;h<=5;h++)for(let k=1;k<=5;k++)for(let u=1;u<=12;u++)for(let v=1;v<=12;v++){
  let m=new Map;for(let i=-h;i<=h;i++)for(let j=-k;j<=k;j++){let s=i*u+j*v;m.set(s,(m.get(s)||0)+(-1)**(h-i+k-j))}
  const A=intervals(h,u),B=intervals(k,v),bp=[...new Set([0,...[...m.keys()].map(Math.abs)])].sort((a,b)=>a-b);
  for(const x of bp){let S=[...m].reduce((a,[s,c])=>a+c*Math.max(0,Math.abs(s)-x),0),length=0;
   for(const [l,r] of A)for(const [L,R] of B)length+=Math.max(0,Math.min(r,x-L)-Math.max(l,x-R));
   ok(S===2*length&&length>=0,"tail overlap");hingeChecks++;if(length===0)zero++;else positiveLength++;
  }configurations++;
 }
 const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
 const next=n=>{while(!prime(n))n++;return n};
 function divs(f){let a=[[1n,1]];for(const [p,h] of f){let b=[];for(const [d,c] of a)for(let i=0;i<=h;i++)b.push([d*BigInt(p)**BigInt(i),c*(-1)**i]);a=b}return a}
 function expA(f){let t=f.reduce((a,[p,h])=>a*BigInt(p)**BigInt(h),1n),num=1n,den=1n;for(const [d,c] of divs(f))if(d*d<t){if(c===1){num*=t;den*=d*d}else{num*=d*d;den*=t}}return [num,den]}
 let arithmetic=0,strict=0,nulls=0,highExponents=0;
 for(const r of [2,3,5,7])for(const s of [3,5,7,11].filter(s=>s>r))for(let h=1;h<=3;h++)for(let k=1;k<=3;k++){
  let a=r**h*s**k,p=next(a+1);
  for(const factor of [1,2,7,31]){let q=next(factor*p+1);const P=BigInt(p),Q=BigInt(q),a2=BigInt(a)**2n;const [num,den0]=expA([[r,2*h],[s,2*k],[p,1],[q,1]]),den=den0*P*P;
   let en=1n,ed=1n;for(const [d,c] of divs([[r,2*h],[s,2*k]])){let v=a2,w=d*d;if(v<w)[v,w]=[w,v];if(v*P>w*Q){if(c===1){en*=w*Q;ed*=v*P}else{en*=v*P;ed*=w*Q}}}
   ok(num*ed===den*en&&num<=den,"arithmetic sign");arithmetic++;if(num<den)strict++;else nulls++;if(h+k>2)highExponents++;
  }
 }
 return {configurations,hingeChecks,zero,positiveLength,arithmetic,strict,nulls,highExponents};
}
console.log(JSON.stringify(run(),null,2));
