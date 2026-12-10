"use strict";
// Finite checks, not certification of the analytic theorem.
function run(){
 const check=(v,s)=>{if(!v)throw Error(s)}, gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a}, lcm=(a,b)=>a/gcd(a,b)*b;
 function fac(x){let f=[];for(let p=2;p*p<=x;p++){if(x%p===0){let e=0;while(x%p===0){x/=p;e++}f.push([p,e])}}if(x>1)f.push([x,1]);return f}
 function mu(x){const f=fac(x);return f.some(([p,e])=>e>1)?0:(-1)**f.length}
 function lam(x){return (-1)**fac(x).reduce((s,[p,e])=>s+e,0)}
 function divisors(x){let ds=[1];for(const [p,e] of fac(x)){const old=ds.slice();let q=1;for(let j=1;j<=e;j++){q*=p;for(const d of old)ds.push(d*q)}}return ds}
 let tests=[];
 for(let d=1;d<=80;d++)for(let m=d+1;m<=100;m++)for(const Q of [1,6,35]){
  let v=0; if(gcd(d*m,Q)===1)for(const k of divisors(gcd(d,m))){if(!mu(k)||gcd(d/k,k*Q)!==1)continue;let u=d/k,w=m/k,M=k*Q;for(let a=1;a*a<=w;a++)if(w%(a*a)===0&&gcd(a,M)===1)for(const e of divisors(M))if(w%(a*a*e)===0)v+=mu(u)*mu(a)*mu(e)}
  check(v===mu(d)*mu(m)**2*+(gcd(d,m)===1&&gcd(d*m,Q)===1),"expansion");
 }
 tests.push("expansao exata por k,a,e");
 for(let t=2;t<=4000;t++){
  let A=0,C=0,P=0;for(const d of divisors(t)){let m=t/d;if(d>=m)continue;const f=fac(m),h=fac(d);const ld=h.reduce((s,[p,e])=>s+e*(1+p%7),0),lm=f.reduce((s,[p,e])=>s+e*(1+p%7),0);A+=lam(d)*(lm-ld);C+=lam(d)*2**fac(gcd(d,m)).length*(lm-ld);P+=mu(d)*mu(m)**2*+(gcd(d,m)===1)*(lm-ld)}
  const f=fac(t);check(P===mu(t)**2*A,"squarefree");if(mu(t)!==0)check(A===C,"corrected sf");
  if(mu(t)===-1)check(P===(f.length===1?1+f[0][0]%7:0),"prime projection");
 }
 tests.push("projecao livre de quadrados ate 4000");
 const ps=[2,3,5,7,11];const rad=ps.reduce((a,b)=>a*b,1);for(const Q of divisors(rad)){
  // Common denominator rad^2: sum over squarefree k coprime Q of product of local factors.
  let num=0n;for(const k of divisors(rad))if(gcd(k,Q)===1){let v=1n;for(const p of ps){const P=BigInt(p);v*=Q%p===0?P*P:k%p===0?1n:P*P-1n}num+=v}
  check(num===BigInt(rad)**2n,"Euler");
 }
 tests.push("produto de Euler finito BigInt");
 for(let b=1;b<=24;b++)for(let c=1;c<=24;c++){const common=new Set();for(let h=1;h<=120;h++)for(let j=1;j<=120;j++)if(h*c===j*b)common.add(h*gcd(b,c)/b);for(const i of common)check(Number.isInteger(i),"frequency");check(lcm(b,c)===b*c/gcd(b,c),"lcm")}
 for(const p of [29,31,37])for(const q of [29,31,37])if(p!==q)for(let b=1;b<=10;b++)for(let c=1;c<=10;c++)for(let h=1;h<=12;h++)for(let j=1;j<=12;j++)check(h*c*q!==j*b*p,"resonance");
 tests.push("frequencias comuns e nao ressonancia");
 for(const x of [0.01,0.1,1,10,100])for(let G=1;G<=20;G++){let s=0;for(let j=1;j<=1000;j++)s+=2/(1+j/(G*x))**4;check(s<=2*G*x/3+1e-12,"energy")}
 let lcmSum=0;for(let a=1;a<=200;a++)for(let b=1;b<=200;b++)lcmSum+=1/lcm(a,b)**2;check(lcmSum<(Math.PI**2/6)**3,"lcm sum");
 tests.push("energia e soma de mmc");
 function seg(n){let lo=n*n+1,hi=(n+1)**2;let rem=Array.from({length:hi-lo},(_,i)=>lo+i),fs=rem.map(()=>[]);for(let p=2;p<=n+1;p++)if(fac(p).length===1&&fac(p)[0][1]===1){for(let t=Math.ceil(lo/p)*p;t<hi;t+=p){let i=t-lo,e=0;while(rem[i]%p===0){rem[i]/=p;e++}if(e)fs[i].push([p,e])}}for(let i=0;i<rem.length;i++)if(rem[i]>1)fs[i].push([rem[i],1]);return fs}
 const rows=[];for(const n of [512,2048,8192,32768]){const fs=seg(n),H=2*n+1;for(const z of [1,7,23,97]){let sf=0,rep=0,prime=0,ct=0;for(let i=0;i<fs.length;i++){const f=fs[i],t=n*n+1+i;if(f[0][0]<=z)continue;let ds=[[1,1,1]];for(const [p,e] of f){const old=ds.slice();let q=1;for(let j=1;j<=e;j++){q*=p;for(const [d,s,c] of old)ds.push([d*q,s*(-1)**j,c*(j<e?2:1)])}}const u=(i+1)/H,w=30*u*u*(1-u)**2;let C=0;for(const [d,s,c] of ds)if(d<=n)C+=s*c*Math.log(t/(d*d));const v=w*C/H;if(f.every(([p,e])=>e===1)){sf+=v;ct++;if(f.length===1)prime+=v}else rep+=v}rows.push([n,z,ct,sf,rep,prime].map((x,i)=>i<3?x:x.toFixed(8)))}} 
 return {tests,rows,lcmSum};
}
console.log(JSON.stringify(run(),null,2));
