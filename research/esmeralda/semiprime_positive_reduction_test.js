"use strict";
// Exact finite checks; not an asymptotic proof.
function run(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 function factor(x){const f=[];for(let p=2;p*p<=x;p++){if(x%p)continue;let e=0;while(x%p===0){x/=p;e++}f.push([p,e])}if(x>1)f.push([x,1]);return f}
 function divs(f){let d=[[1,1]];for(const [p,e] of f){const r=[];for(const [v,s] of d)for(let j=0;j<=e;j++)r.push([v*p**j,s*(j%2?-1:1)]);d=r}return d}
 function ratio(t,n){let num=1n,den=1n;for(const [d,s] of divs(factor(t)))if(d<=n){const x=BigInt(t),y=BigInt(d)**2n;if(s===1){num*=x;den*=y}else{num*=y;den*=x}}return [num,den]}
 const primes=Array.from({length:173},(_,i)=>i+2).filter(x=>factor(x).length===1&&factor(x)[0][1]===1&&x<=173);
 let cases=0,long=0,boundary=0,overlap=0,negative=0,positiveCriterion=0,physical=0,physicalNegative=0,tailChecks=0;
 function check(a,p,q,n,phys){const t=a*a*p*q, f=factor(a),d=f.reduce((s,[r,e])=>s*(2*e+1),1),ep=f.find(([r])=>r===p)?.[1]??0;
 const [num,den]=ratio(t,n), P=BigInt(p), A=BigInt(a), surrogate=P**BigInt(2*(ep+1));
 assert(num<=den*P**BigInt(2*d)&&num*P**BigInt(2*d)>=den,"global "+t);
 assert(surrogate<=P**BigInt(2*d),"surrogate "+t);
 if(a%p===0||a%q===0)overlap++;
 if(q>n){assert(num===den*surrogate,"long "+t);long++}
 if(a*a*p<=n)assert(q>n,"cut "+t);
 if(p>a&&q>a){
   const e=A**BigInt(2*d);
   assert(num<=den*surrogate*e&&num*e>=den*surrogate,"lip "+t);
   if(P>=A**BigInt(d)){assert(num>=den,"positive "+t);positiveCriterion++}
   if(q>=p*a*a)assert(num===den*surrogate,"plateau "+t);
 }
 if(a*a*p>n){boundary++}
 if(num<den){negative++;assert(q<=n,"negative long "+t);if(phys)physicalNegative++}
 if(phys)physical++;else cases++;
 }
 for(let a=1;a<=32;a++)for(const p of primes.filter(p=>p<=61))for(const q of primes.filter(q=>q>p)){const t=a*a*p*q,n=Math.floor(Math.sqrt(t));check(a,p,q,n,false)}
 for(let n=40;n<=400;n+=6){const X=n*n,B=(n+1)**2;const hist=new Map();for(let t=X+1;t<B;t++){
 const f=factor(t),odd=f.filter(([p,e])=>e%2).map(([p])=>p);if(odd.length!==2)continue;
 const a=f.reduce((v,[p,e])=>v*p**Math.floor(e/2),1);check(a,odd[0],odd[1],n,true);hist.set(a,(hist.get(a)??0)+1)
 }
 for(const [a,count] of hist){const mult=Math.floor((B-1)/(a*a))-Math.floor(X/(a*a));assert(count<=mult,"tail count");tailChecks++}
 }
 const [u,v]=ratio(315,17);assert(81n*u===49n*v,"315");
 return {cases,long,boundary,overlap,negative,positiveCriterion,physical,physicalNegative,tailChecks};
}
console.log(JSON.stringify(run()));
