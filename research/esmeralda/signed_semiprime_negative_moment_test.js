"use strict";
function run(){
 const ok=(x,m)=>{if(!x)throw Error(m)};
 const primes=Array.from({length:211},(_,i)=>i+1).filter(x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d));
 function divisors(f){let d=[[1n,1]];for(const [p,h] of f){let z=[];for(const [v,s] of d)for(let j=0;j<=h;j++)z.push([v*BigInt(p)**BigInt(j),s*((j%2)?-1:1)]);d=z}return d}
 function expA(f){const ds=divisors(f),t=f.reduce((v,[p,h])=>v*BigInt(p)**BigInt(h),1n);let n=1n,d=1n;for(const [v,s] of ds){if(v*v<t){if(s===1){n*=t;d*=v*v}else{n*=v*v;d*=t}}}return [n,d]}
 let exact=0,primeCases=0,primeNegative=0,primeZero=0,positive=0;
 const cores=[...primes.filter(p=>p<=31).map(p=>[[p,1]]),[[2,2]],[[2,1],[3,1]],[[2,2],[3,1]],[[2,1],[3,1],[5,1]],[[2,1],[3,1],[7,1]],[[3,1],[5,1],[7,1]]];
 for(const f of cores){const a=f.reduce((v,[p,h])=>v*BigInt(p)**BigInt(h),1n),a2=a*a,af=f.map(([p,h])=>[p,2*h]);const single=f.length===1&&f[0][1]===1;
 for(const p of primes.filter(p=>p<=151&&BigInt(p)>a))for(const q of primes.filter(q=>q>p)){const P=BigInt(p),Q=BigInt(q),[n,d]=expA([...af,[p,1],[q,1]]),dn=d*P*P;let en=1n,ed=1n;
 for(const [v,s] of divisors(af)){let u=a2,w=v*v;if(u<w)[u,w]=[w,u];if(u*P>w*Q){if(s===1){en*=w*Q;ed*=u*P}else{en*=u*P;ed*=w*Q}}}
 ok(n*ed===dn*en,"physical");exact++;if(n>dn)positive++;
 if(single){primeCases++;const c=a2*P;const [pn,pd]=Q<c?[Q*Q,c*c]:[1n,1n];ok(n*pd===dn*pn,"prime formula");if(n<dn)primeNegative++;else {ok(n===dn,"prime sign");primeZero++}}
 }}
 let moments=0,breakpointChecks=0;
 for(let j=1;j<=4;j++)for(let seed=1;seed<=100;seed++){const f=Array.from({length:j},(_,i)=>[1+(seed*(i+3)+7*i)%11,1+(seed*(i+1)+i)%3]);let m=new Map([[0,1]]);
 for(const [w,h] of f){const z=new Map;for(const [s,c] of m)for(let k=0;k<=2*h;k++){const v=s+2*(h-k)*w;z.set(v,(z.get(v)||0)+c*(k%2?-1:1))}m=z}
 const mass=[...m.values()].reduce((a,b)=>a+b,0),M2=[...m].reduce((a,[s,c])=>a+c*s*s,0),expected=4*f.reduce((a,[w,h])=>a+h*(h+1)*w*w,0);ok(mass===1&&M2===expected,"moment");
 const bp=[...new Set([0,...[...m.keys()].map(Math.abs)])].sort((a,b)=>a-b),delta=x=>-[...m].reduce((a,[s,c])=>a+c*Math.max(0,Math.abs(s)-x),0);let twice=0;for(let i=1;i<bp.length;i++){twice+=(bp[i]-bp[i-1])*(delta(bp[i])+delta(bp[i-1]));breakpointChecks++}ok(twice===-M2&&twice<0,"integral");moments++}
 return {exact,primeCases,primeNegative,primeZero,positive,moments,breakpointChecks}
}
console.log(JSON.stringify(run(), null, 2));
