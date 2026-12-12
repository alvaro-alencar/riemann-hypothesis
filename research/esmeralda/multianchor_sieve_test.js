function run(){
 const assert=(b,s)=>{if(!b)throw Error(s)};
 const C=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v)};
 const pc=x=>{let v=0;while(x){x&=x-1;v++}return v};
 let rng=91023;const rand=n=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%n};
 let vectors=0,anchorCases=0,witnessChecks=0,disjointChecks=0,weightTerms=0,physicalVectors=0,physicalWitnesses=0,physicalTerms=0,exactWindows=0,windowIntegers=0,windowCases=0,aggregateChecks=0,integralChecks=0;
 function coeff(w){
   const T=w.reduce((a,b)=>a+b,0),n=w.length;let A=0;
   const ss=new Int32Array(1<<n),par=new Int8Array(1<<n);par[0]=1;
   for(let mask=0;mask<ss.length;mask++){
     if(mask){const bit=mask&-mask,prev=mask^bit;ss[mask]=ss[prev]+w[31-Math.clz32(bit)];par[mask]=-par[prev]}
     A+=par[mask]*Math.max(0,T-2*ss[mask]);weightTerms++;
   }return A;
 }
 function testWeights(w){
   const m=w.length/2,T=w.reduce((a,b)=>a+b,0),A=coeff(w),Ka=2*C(2*m-2,m-1),Ko=m>=3?4*C(2*m-3,m-3):0,O=Math.max(0,(-1)**m*A);
   assert(Math.abs(A)<=Ka*w[0],"absolute coefficient");
   if(m>=3)assert(O<=Ko*w[0],"opposite coefficient");
   let prev=0;
   for(let ell=1;ell<m;ell++){
     const N=2*m-ell,k=m-1-ell,B=C(N-1,k),q=w[ell-1],base=w.slice(0,ell).reduce((a,b)=>a+b,0),bad=new Set();
     let good=0;
     for(let mask=0;mask<(1<<N);mask++)if(pc(mask)===k){
       let d=base;for(let i=0;i<N;i++)if(mask>>i&1)d+=w[ell+i];witnessChecks++;
       if(2*(d+q)<=T)good++;else bad.add(mask);
     }
     assert(good>=B,"multi-anchor EKR count");
     if(k>0)for(const u of bad){
       const rest=((1<<N)-1)^u;
       for(let v=rest;v;v=(v-1)&rest)if(pc(v)===k){assert(!bad.has(v),"disjoint bad witnesses");disjointChecks++;}
     }
     assert(B*Math.abs(A)<=Ka*w[0]*good,"weighted absolute cover");
     if(m>=3)assert(B*O<=Ko*w[0]*good,"weighted opposite cover");
     anchorCases++;
   }vectors++;
 }
 for(let m=2;m<=6;m++){
   for(let j=0;j<140;j++)testWeights(Array.from({length:2*m},()=>1+rand(70)).sort((a,b)=>a-b));
   for(let j=1;j<=10;j++){
     testWeights(Array(2*m).fill(j));testWeights([...Array(2*m-1).fill(j),3*j]);
     testWeights([1,...Array(2*m-1).fill(j+1)]);
   }
 }
 const primes=N=>{const s=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!s[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)s[j]=1}return p};
 const ps=primes(2000);
 function testPhysical(p){
   const m=p.length/2,t=p.reduce((a,b)=>a*BigInt(b),1n),ex=new Array(p.length).fill(0);
   for(let mask=0;mask<(1<<p.length);mask++){
     let d=1n;for(let i=0;i<p.length;i++)if(mask>>i&1)d*=BigInt(p[i]);physicalTerms++;
     if(d*d<t){const s=(-1)**pc(mask);for(let i=0;i<p.length;i++)ex[i]+=s*(mask>>i&1?-1:1)}
   }
   let num=1n,den=1n;for(let i=0;i<p.length;i++)if(ex[i]>0)num*=BigInt(p[i])**BigInt(ex[i]);else den*=BigInt(p[i])**BigInt(-ex[i]);
   const max=num>den?num:den,min=num>den?den:num,Ka=2*C(2*m-2,m-1);
   assert(max<=min*BigInt(p[0])**BigInt(Ka),"physical absolute cap");
   if(m>=3){const Ko=4*C(2*m-3,m-3),a=(-1)**m===1?num:den,b=(-1)**m===1?den:num;assert(a<=b*BigInt(p[0])**BigInt(Ko),"physical opposite cap")}
   for(let ell=1;ell<m;ell++){
     const N=2*m-ell,k=m-1-ell,q=BigInt(p[ell-1]),base=p.slice(0,ell).reduce((a,b)=>a*BigInt(b),1n);
     let good=0;
     for(let mask=0;mask<(1<<N);mask++)if(pc(mask)===k){
       let d=base;for(let i=0;i<N;i++)if(mask>>i&1)d*=BigInt(p[ell+i]);
       if(d*d*q*q<=t){assert(t%d===0n,"physical divides");let v=t/d;for(let i=0;i<ell;i++)assert(v%BigInt(p[i])!==0n,"cofactor excludes anchors");good++}physicalWitnesses++;
     }
     assert(good>=C(N-1,k),"physical anchored count");
   }physicalVectors++;
 }
 for(let m=2;m<=6;m++)for(let j=0;j<36;j++){const s=new Set();while(s.size<2*m)s.add(ps[rand(ps.length)]);testPhysical([...s].sort((a,b)=>a-b))}
 for(let m=2;m<=6;m++)testPhysical(ps.slice(0,2*m));
 // Exact aggregate cover with integer additive surrogate weights p_i, not log p_i.
 for(const n of [128,256,512,1024,2048,4096,8192,16384]){
   const X=n*n,H=2*n+1,pp=primes(n),fac=Array.from({length:H},()=>[]),rem=Array.from({length:H},(_,i)=>X+i),sf=new Uint8Array(H).fill(1);
   for(const p of pp)for(let t=Math.ceil((X+1)/p)*p;t<X+H;t+=p){
     const i=t-X;let e=0;while(rem[i]%p===0){rem[i]/=p;e++}if(e){fac[i].push(p);if(e>1)sf[i]=0}
   }
   for(let i=1;i<H;i++)if(rem[i]>1)fac[i].push(rem[i]);
   const W=i=>30n*BigInt(i)**2n*BigInt(H-i)**2n;
   const L=new Map(),R=new Map(),witness=new Map();
   for(let i=1;i<H;i++){
     windowIntegers++;
     if(!sf[i]||fac[i].length<4||fac[i].length%2)continue;
     const p=fac[i],m=p.length/2;if(m>5)continue;const A=Math.abs(coeff(p)),K=2*C(2*m-2,m-1);windowCases++;
     for(let ell=1;ell<m;ell++){
       const key=`${m}:${ell}`,N=2*m-ell,k=m-1-ell,B=C(N-1,k),q=p[ell-1],base=p.slice(0,ell).reduce((a,b)=>a*b,1);
       L.set(key,(L.get(key)||0n)+BigInt(B*A)*W(i));
       if(!witness.has(key))witness.set(key,new Map());
       for(let mask=0;mask<(1<<N);mask++)if(pc(mask)===k){
         let d=base;for(let j=0;j<N;j++)if(mask>>j&1)d*=p[ell+j];
         if(BigInt(d)**2n*BigInt(q)**2n>BigInt(X+i))continue;
         R.set(key,(R.get(key)||0n)+BigInt(K*p[0])*W(i));
         witness.get(key).set(d,{q,p:p[0],K});
       }
     }
   }
   for(const [key,left] of L){
     assert(left<=(R.get(key)||0n),"aggregate exact witness cover");aggregateChecks++;
     let relaxed=0n;
     for(const [d,a] of witness.get(key)||[]){
       for(let t=(Math.floor(X/d)+1)*d;t<X+H;t+=d){
         let v=t/d,rough=true;for(const p of pp){if(p>a.q)break;if(v%p===0){rough=false;break}}
         if(rough)relaxed+=BigInt(a.K*a.p)*W(t-X);
       }
     }
     assert((R.get(key)||0n)<=relaxed,"aggregate relaxation");aggregateChecks++;
   }exactWindows++;
 }
 const simpson=(f,a,b,N=20000)=>{let s=f(a)+f(b);for(let i=1;i<N;i++)s+=(i%2?4:2)*f(a+(b-a)*i/N);return s*(b-a)/(3*N)};
 let maxIntegralError=0;
 for(const r of [0.001,0.01,0.05,0.1,0.2,0.3,1/3]){
   const v1=simpson(v=>(v-r)/(v*v),r,1/3);
   const v2=simpson(v=>(1-r-2*v)/(v*v),1/3,(1-r)/2);
   const exact=Math.log(4/(27*r*(1-r)**2));
   const err=Math.abs(v1+v2-exact);assert(err<0.000002,"six-factor integral formula");maxIntegralError=Math.max(maxIntegralError,err);integralChecks++;
 }
 const comparisons=[3,4,5,6].map(m=>{
   const rho=1e-12,L=Math.log(1/(m*rho)),U=Math.log(1/(2*rho)),fact=k=>Array.from({length:k},(_,i)=>i+1).reduce((a,b)=>a*b,1);
   const Ka=2*C(2*m-2,m-1),Ko=4*C(2*m-3,m-3);
   const oldAbsLower=4*m/(m-1)*L**(m-1)/fact(m-1),oldOppLower=4*(m-2)/(m-1)*L**(m-1)/fact(m-1);
   return {m,rho,oldAbsLower,newAbsUpper:2*Ka*U,oldOppLower,newOppUpper:2*Ko*U};
 });
 return {vectors,anchorCases,witnessChecks,disjointChecks,weightTerms,physicalVectors,physicalWitnesses,physicalTerms,exactWindows,windowIntegers,windowCases,aggregateChecks,integralChecks,maxIntegralError,comparisons};
}
console.log(JSON.stringify(run(),null,2));
