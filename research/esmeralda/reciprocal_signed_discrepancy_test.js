"use strict";
function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const N=12000,mu=new Int8Array(N+1),lam=new Int8Array(N+1),spf=new Int32Array(N+1);
 mu[1]=lam[1]=1;
 for(let i=2;i<=N;i++){if(!spf[i])for(let j=i;j<=N;j+=i)if(!spf[j])spf[j]=i;let p=spf[i],r=i/p;lam[i]=-lam[r];mu[i]=r%p===0?0:-mu[r]}
 const divs=n=>{let a=[];for(let i=1;i*i<=n;i++)if(n%i===0){a.push(i);if(i*i!==n)a.push(n/i)}return a};
 let square=0,vaughan=0,bonf=0,band=0,floor=0,projector=0,derivative=0,phase=0,cs=0,maxPhaseError=0;
 for(let n=1;n<=N;n++){
   let x=0;for(let a=1;a*a<=n;a++)if(n%(a*a)===0)x+=mu[n/(a*a)];assert(x===lam[n],"lambda convolution");square++;
   const ds=divs(n);
   for(const w of [2,3,7,13,25,51]){let rhs=n<=w?2*mu[n]:0;for(const b of ds)for(const c of divs(n/b)){if(b<=w&&c<=w)rhs-=mu[b]*mu[c];if(b>w&&c>w)rhs+=mu[b]*mu[c]}assert(rhs===mu[n],"Vaughan");vaughan++}
 }
 const primes=[2,3,5,7,11,13,17,19];
 const rough=(v,q)=>!primes.some(p=>p<=q&&v%p===0);
 const binom=(r,k)=>{if(k>r)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(r-i+1)/i;return x};
 for(let u=1;u<=150;u++)for(let v=1;v<=150;v++)for(const q of [3,7,13]){
   const r=primes.filter(p=>p<=q&&u*v%p===0).length;
   for(const k of [2,4,6]){let pol=0;for(let j=0;j<=k;j++)pol+=(-1)**j*binom(r,j);assert(0<=pol-Number(rough(u*v,q))&&pol-Number(rough(u*v,q))<=binom(r,k),"Bonferroni");bonf++}
 }
 for(let n=50;n<=530;n+=20)for(const p of [2,3,5,7])for(const q of [3,5,7,11,13])if(p<q){
   let d=p*q,H=2*n+1;
   for(const ell of [1,2,3,p,p*p-1].filter((x,i,a)=>x<p*p&&a.indexOf(x)===i)){
     const A=n*n+Math.floor(H/5),B=n*n+Math.floor(4*H/5);
     let signed=0,even=0,exact=0,approx=0,boundary=0;
     for(let v=Math.max(1,Math.floor(n/d));v<=n+1;v++){
       let lo=Math.floor(A/(d*v))+1,hi=Math.floor(B/(d*v));
       const den=d*v, cnt=hi-lo+1;
       assert(cnt*den===B-A+(A%den)-(B%den),"floor sign");floor++;
       const frozen=n*n*ell<d*d*v*v&&v*v*ell<n*n;
       for(let u=lo;u<=hi;u++){
         const real=ell*u<d*v&&ell*v<d*u;
         const diff=Number(real)-Number(frozen);
         exact+=Number(real);approx+=Number(frozen);boundary+=Math.abs(diff);
         if(real&&rough(u*v,q)&&u<=N&&v<=N){signed+=lam[v];if(lam[u]*lam[v]===1)even+=lam[u];projector++}
         band++;
       }
     }
     assert(Math.abs(exact-approx)<=boundary&&boundary<=12,"boundary count");
     assert(signed===even,"parity projector");
   }
 }
 for(let M of [100,250,1000,2500])for(let L of [20,50,100,200])for(let l=L;l<2*L;l+=3)for(let delta of [1,2,7])if(l+delta<=2*L){
   const k=3,T=M*L*M*2,c=k*T*(1/l-1/(l+delta)),F=Math.abs(c)/M;
   for(let x=M;x<2*M;x+=Math.floor(M/7))for(let r of [1,3,9]){
     let dd=2*c*(1/(x+r)**3-1/x**3),norm=F*r/M**3,ratio=Math.abs(dd)/norm;
     assert(ratio>0.1&&ratio<=6.01,"second derivative of difference");derivative++;
     const a=k*T/(x*l)-k*T/(x*(l+delta)),b=c/x,err=Math.abs(a-b);assert(err<1e-6,"reciprocal phase");maxPhaseError=Math.max(maxPhaseError,err);phase++;
   }
 }
 for(let M of [25,50,100,200])for(let R of [2,5,10,15])if(R<=M)for(let C of [13,101,1000,10001]){
   const z=Array.from({length:M},(_,i)=>[Math.cos(2*Math.PI*C/(M+i)),Math.sin(2*Math.PI*C/(M+i))]);let re=0,im=0;
   for(const [a,b] of z){re+=a;im+=b}
   let rhs=R*M;for(let r=1;r<R;r++){let a=0,b=0;for(let i=0;i+r<M;i++){a+=z[i+r][0]*z[i][0]+z[i+r][1]*z[i][1];b+=z[i+r][1]*z[i][0]-z[i+r][0]*z[i][1]}rhs+=2*(R-r)*Math.hypot(a,b)}
   assert(R*R*(re*re+im*im)<=(M+R-1)*rhs+1e-6,"differencing");cs++;
 }
 return {square,vaughan,bonf,band,floor,projector,derivative,phase,cs,maxPhaseError};
}
console.log(JSON.stringify(run(), null, 2));
