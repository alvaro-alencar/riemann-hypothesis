// Etapa 153. node collective_fourier_tilt_test.js
// Exact integer geometry and finite Euler product; floating-point Fourier diagnostic.
function run(){
 const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
 const add=([a,b],[c,d])=>{let x=a*d+c*b,y=b*d,g=gcd(x,y);return [x/g,y/g];};
 const le=([a,b],[c,d])=>a*d<=c*b;
 function norms(v){
   let l=[0n,1n],s=0n,cross=0;
   for(let i=1;i<v.length;i++){
     const x=BigInt(v[i-1]),y=BigInt(v[i]),a=x<0n?-x:x,b=y<0n?-y:y;
     s+=x*x+x*y+y*y;
     if(x*y<0n){l=add(l,[a*a+b*b,a+b]);cross++;}
     else l=add(l,[a+b,1n]);
   }
   return {l,s,cross}; // l = 2*L1, s=3*L2^2
 }
 function transform(v,k){ // sampled DFT, not continuous Fourier
   let re=0,im=0;
   for(let j=0;j<v.length;j++){re+=v[j]*Math.cos(k*j);im-=v[j]*Math.sin(k*j);}
   return [re,im];
 }
 let geom=0,crossings=0,fourier=0,maxError=0;
 for(let a=1;a<=5;a++)for(let b=a;b<=8;b++){
   let v=Array.from({length:2*(a+b)+1},(_,i)=>Math.max(0,Math.min(2*a,a+b-Math.abs(i-a-b))));
   const base=norms(v);
   if(base.l[0]!==BigInt(8*a*b)||base.l[1]!==1n)throw Error("T mass");
   function rec(v,lo,depth){
     if(!depth)return;
     let old=norms(v);
     for(let r=lo;r<=lo+2;r++){
       let w=Array(v.length+2*r).fill(0);
       for(let j=0;j<v.length;j++){w[j+2*r]+=v[j];w[j]-=v[j];}
       let next=norms(w);
       if(!le(next.l,[2n*old.l[0],old.l[1]])||next.s>4n*old.s)throw Error("contraction");
       crossings+=next.cross;geom++;
       for(const k of [0.13,0.41,1.17]){
         const [u,vv]=transform(v,k),[x,y]=transform(w,k);
         const c=Math.cos(2*r*k)-1,d=-Math.sin(2*r*k);
         const error=Math.hypot(x-(c*u-d*vv),y-(d*u+c*vv));
         const scale=1+w.reduce((s,t)=>s+Math.abs(t),0);
         maxError=Math.max(maxError,error/scale);
         if(error>1e-11*scale)throw Error("Fourier multiplier");
         fourier++;
       }
       rec(w,r,depth-1);
     }
   }
   rec(v,b,4);
 }
 const primes=[3,5,7,11,13,17,19,23,29,31].map(BigInt);
 // w_j = (j+1)/11 in [0,1]; t=3/2; common denominator per prime: 22*(p+2).
 let euler=0,subsets=0;
 for(let n=1;n<=primes.length;n++){
   let sum=0n,prod=1n;
   for(let j=0;j<n;j++)prod*=22n*primes[j]+6n*BigInt(j+1);
   for(let mask=0;mask<(1<<n);mask++){
     let v=1n;
     for(let j=0;j<n;j++)v*=mask&(1<<j)?6n*BigInt(j+1):22n*primes[j];
     sum+=v;subsets++;
   }
   if(sum!==prod)throw Error("tilted Euler product");
   euler++;
 }
 const max=1000000,composite=new Uint8Array(max+1),ps=[];
 for(let p=2;p<=max;p++)if(!composite[p]){
   ps.push(p);if(p*p<=max)for(let j=p*p;j<=max;j+=p)composite[j]=1;
 }
 const diagnostic=[];
 for(const R of [2,3])for(const xi of [0,0.4,1.3]){
   let integral=0,N=20000;
   for(let j=0;j<N;j++){
     let x=1+(R-1)*(j+.5)/N;
     integral+=2*(1.5*Math.sin(xi*x)**2-1)/x*(R-1)/N;
   }
   const vals=[];
   for(const q of [10,30,100]){
     let logprod=0, count=0;
     for(const p of ps){
       if(p<=q)continue;if(p>q**R)break;
       const w=1.5*Math.sin(xi*Math.log(p)/Math.log(q))**2;
       logprod+=Math.log1p(2*(w-1)/(p+2));count++;
     }
     vals.push([q,count,logprod]);
   }
   diagnostic.push({R,xi,integral,vals});
 }
 return {geom,crossings,fourier,maxError,euler,subsets,diagnostic};
}
console.log(JSON.stringify(run()));
