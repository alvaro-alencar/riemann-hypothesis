"use strict";
function run(){
 const check=(x,msg)=>{if(!x)throw Error(msg)};
 function factor(t){let out=[];for(let p=2;p*p<=t;p++){if(t%p)continue;let e=0;while(t%p===0){t/=p;e++}out.push([p,e])}if(t>1)out.push([t,1]);return out}
 function ratio(t){let ds=[[1,1]];for(const [p,e] of factor(t)){let d2=[];for(const [d,s] of ds){let q=1;for(let k=0;k<=e;k++,q*=p)d2.push([d*q,k%2?-s:s])}ds=d2}let u=1n,v=1n;for(const [d,s] of ds)if(d*d<t){let T=BigInt(t),D=BigInt(d)**2n;if(s===1){u*=T;v*=D}else{u*=D;v*=T}}return [u,v]}
 const primes=[];for(let p=2;p<=4096;p++)if(factor(p).length===1&&factor(p)[0][1]===1)primes.push(p);
 let cases=0,plateau=0,central=0,overlap=0,primeChecks=0,zeroCentral=0;
 for(let a=2;a<=18;a++){
  let af=factor(a),D=af.reduce((s,[p,e])=>s*(2*e+1),1);
  for(const p of primes.filter(x=>x<=100))for(const q of primes.filter(x=>x>p&&x<=230)){
   const b=p*q;if(b<a*a)continue;
   let m=af.reduce((s,[r,e])=>s*((r===p||r===q)?e+1:1),1);
   if(m>1)overlap++;
   const [u,v]=ratio(a*a*b),w=v*BigInt(p)**BigInt(2*m);
   const bound=BigInt(a)**BigInt(2*D);
   check(u<=w*bound&&w<=u*bound,"absolute bound");
   cases++;
   if(q>=a*a*p){check(u===w,"plateau");plateau++}else{central++;if(u===w)zeroCentral++}
   if(af.length===1&&af[0][1]===1&&m===1){
    const A=BigInt(a*a*p),B=BigInt(q);
    if(B<A)check(u*A*A===w*B*B,"prime signed formula");
    else check(u===w,"prime plateau");
    primeChecks++;
   }
  }
 }
 let rows=[];
 for(const N of [128,256,512,1024,2048,4096]){
  let pairs=0,inside=0,mass=0;
  for(const p of primes.filter(p=>20*p>=11*N&&5*p<=3*N))for(const q of primes.filter(q=>5*q>=4*N&&10*q<=9*N)){
   let t=4*p*q,n=Math.floor(Math.sqrt(t)),H=2*n+1,v=(t-n*n)/H;
   check(n>=N&&n<2*N&&v>0&&v<1&&q<4*p,"box");
   let e=2*Math.log(4*p/q);
   check(e>=2*Math.log(22/9)-1e-12,"lower");
   pairs++;if(v>=0.05&&v<=0.95)inside++;
   mass+=30*v*v*(1-v)*(1-v)*e/H/N;
  }
  rows.push({N,pairs,inside,normalizedMean:mass,scaled:mass*Math.log(N)**2});
 }
 return {cases,plateau,central,overlap,primeChecks,zeroCentral,rows};
}
console.log(JSON.stringify(run(),null,2));
