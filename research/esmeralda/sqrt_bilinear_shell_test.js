function run(){
 const assert=(v,s)=>{if(!v)throw Error(s)};
 const w=x=>30*x*x*(1-x)*(1-x);
 const spf=new Int32Array(400001);
 for(let p=2;p<spf.length;p++)if(!spf[p])for(let j=p;j<spf.length;j+=p)if(!spf[j])spf[j]=p;
 const lam=new Int8Array(spf.length),sf=new Uint8Array(spf.length);lam[1]=sf[1]=1;
 for(let t=2;t<spf.length;t++){const p=spf[t],v=t/p;lam[t]=-lam[v];sf[t]=sf[v]&&v%p!==0?1:0}
 const primes=[2,3,5,7,11,13,17,19];
 let integers=0,witnesses=0,projectors=0,layers=0,kernels=0,aggregates=0,intervals=0,correlations=0,energies=0,fourier=0;
 let maxFourierError=0,maxPhaseError=0;
 for(const N of [30,48,75,110,160,250])for(const [lo,hi] of [[N,2*N],[N,N+Math.ceil(N/3)],[N+Math.floor(N/4),2*N]]){
   let all=0,even=0,contrast=0,signed=0,signU=0,signV=0,wa=0,we=0,wc=0,ws=0,wv=0;
   for(let t=lo*lo+1;t<hi*hi;t++){
     integers++;const n=Math.floor(Math.sqrt(t));if(n*n===t||!sf[t])continue;
     const p=spf[t],q=spf[t/p];if(!primes.includes(p)||!primes.includes(q)||p>=q)continue;
     const d=p*q,uv=t/d;if(uv>1&&spf[uv]<=q)continue;
     const ds=[];for(let u=1;u*u<=uv;u++)if(uv%u===0){ds.push(u);if(u*u!==uv)ds.push(uv/u)}
     for(const u of ds){
       const v=uv/u;let mass=0;
       for(const k of [1,2,3,5,8,13]){
         const U=BigInt(u),V=BigInt(v),D=BigInt(d),K=BigInt(k),T=BigInt(t);
         const a=k<p*p&&K*U<D*V&&K*V<D*U;
         const b=k<p*p&&D*D*U*U>K*T&&K*U*U<T;
         assert(a===b,"exact sqrt band");layers++;if(a)mass++;
       }
       if(!mass)continue;witnesses++;
       const a=lam[u],b=lam[v],I=(1+lam[t])/2;
       assert(lam[t]===a*b&&2*I*a===a+b,"projector");projectors++;
       const H=2*n+1,z=(t-n*n)/H,f=Math.sqrt(t)-n,W=w(z);
       assert(Math.abs(z-f)<=1/(4*H)+1e-12&&Math.abs(W-w(f))<=15/(4*H)+1e-11,"kernel");kernels++;
       all+=mass;even+=I*mass;contrast+=a*b*mass;signed+=I*a*mass;signU+=a*mass;signV+=b*mass;
       wa+=W*mass;we+=W*I*mass;wc+=W*a*b*mass;ws+=W*I*a*mass;wv+=W*b*mass;
     }
   }
   assert(2*even===all+contrast&&signed===signU&&signed===signV,"aggregate");
   assert(Math.abs(2*we-wa-wc)<1e-7&&Math.abs(ws-wv)<1e-7,"weighted aggregate");aggregates+=2;
 }
 let seed=99;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 const E=x=>[Math.cos(2*Math.PI*x),Math.sin(2*Math.PI*x)];
 for(let j=0;j<100;j++){
   const lo=60+rnd(90),hi=lo+10+rnd(30),p=2,q=[3,5,7][rnd(3)],d=p*q,h=1+rnd(5),k=[1,2,3][rnd(3)];
   const P=5+rnd(45),R=5+rnd(45),U=Array.from({length:P},(_,i)=>P+i),V=Array.from({length:R},(_,i)=>R+i);
   const alpha=U.map(()=>rnd(3)-1),beta=V.map(()=>rnd(3)-1);
   const band=(u,v)=>lo*lo<d*u*v&&d*u*v<hi*hi&&k*u<d*v&&k*v<d*u&&k<p*p;
   const rows=V.map(v=>new Set(U.filter(u=>band(u,v))));
   for(let b=0;b<R;b++)for(const u of U){
     const v=V[b],pred=k<p*p&&u>lo*lo/(d*v)&&u>k*v/d&&u<hi*hi/(d*v)&&u<d*v/k;
     assert(pred===rows[b].has(u),"interval");
     const a=[...rows[b]];if(a.length&&u>a[0]&&u<a[a.length-1])assert(pred,"interval contiguous");intervals++;
   }
   let real=0,imag=0,energy=0,expansion=0,diag=0;
   for(let a=0;a<P;a++){
     let x=0,y=0;for(let b=0;b<R;b++)if(rows[b].has(U[a])){const z=E(h*Math.sqrt(d*U[a]*V[b]));x+=beta[b]*z[0];y+=beta[b]*z[1]}
     real+=alpha[a]*x;imag+=alpha[a]*y;energy+=x*x+y*y;
   }
   for(let b=0;b<R;b++)for(let c=0;c<R;c++){
     let x=0,y=0;for(const u of U)if(rows[b].has(u)&&rows[c].has(u)){
       x+=E(h*Math.sqrt(d*u)*(Math.sqrt(V[b])-Math.sqrt(V[c])))[0];
       y+=E(h*Math.sqrt(d*u*V[b])-h*Math.sqrt(d*u*V[c]))[0];
     }
     const err=Math.abs(x-y);maxPhaseError=Math.max(maxPhaseError,err);assert(err<1e-8,"phase");
     expansion+=beta[b]*beta[c]*x;if(b===c)diag+=beta[b]*beta[c]*x;correlations++;
   }
   assert(Math.abs(energy-expansion)<1e-7&&real*real+imag*imag<=P*energy+1e-7&&diag>=0&&diag<=P*R,"energy");energies++;
 }
 for(let i=0;i<=1000;i++){
   const x=i/1000;let f=1;for(let h=1;h<=100;h++)f-=1440*Math.cos(2*Math.PI*h*x)/(2*Math.PI*h)**4;
   const err=Math.abs(f-w(x));maxFourierError=Math.max(maxFourierError,err);assert(err<=480/((2*Math.PI)**4*100**3)+1e-12,"Fourier");fourier++;
 }
 return {integers,witnesses,projectors,layers,kernels,aggregates,intervals,correlations,energies,fourier,maxFourierError,maxPhaseError};
}
console.log(JSON.stringify(run(),null,2));
