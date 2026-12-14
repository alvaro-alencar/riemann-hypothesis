const run=()=>{
 const ck=(x,m)=>{if(!x)throw Error(m)},alpha=2/Math.PI;
 const M=1048576,mark=new Uint8Array(M+1),pr=[];
 for(let p=2;p<=M;p++)if(!mark[p]){pr.push(p);if(p*p<=M)for(let j=p*p;j<=M;j+=p)mark[j]=1}
 const mid=(f,a,b,N)=>{let s=0,h=(b-a)/N;for(let j=0;j<N;j++)s+=f(a+(j+.5)*h);return h*s};
 let primeTests=0,maxLowDiff=0,maxHighExcess=-Infinity,maxPeriodicDiff=0;
 for(const n of [32,128,512,1024]){
  const L=Math.log(n),x=n*n;
  for(const u of [1,2,4,L,2*L,8*L,64*L,256*L]){
   const w=u/L;let S=0;for(const p of pr){if(p>x)break;S+=Math.abs(Math.sin(w*Math.log(p)))/p}
   const I=mid(s=>Math.abs(Math.sin(w*s))/s,Math.log(2),Math.log(x),32768);
   if(w<=1)maxLowDiff=Math.max(maxLowDiff,Math.abs(S-I));
   else maxHighExcess=Math.max(maxHighExcess,S-alpha*Math.log(L)-2*(1-alpha)*Math.log(Math.log(2+w)));
   ck(Number.isFinite(S)&&Number.isFinite(I),"prime finite");
   primeTests++;
  }
 }
 for(let j=0;j<24;j++){
  const a=1+j/3,b=a+100+j*9;
  const I=mid(v=>(Math.abs(Math.sin(v))-alpha)/v,a,b,65536);
  maxPeriodicDiff=Math.max(maxPeriodicDiff,a*Math.abs(I));
  // Primitive of |sin|-2/pi has absolute value at most 2.
  ck(Math.abs(I)<=4/a+1e-6,"periodic integral");
 }
 let physical=0,repeated=0,phaseChecks=0,integrals=0,maxTailRatio=0,maxBracketRatio=0,maxMultiplierRatio=0;
 const phi=s=>s>=1?0:s<=.5?1-3*s**3:(1-s)**2*(2+s);
 for(let j=1;j<=10000;j++){let s=j/10000,q=Math.abs(1-phi(s))/s**2;maxMultiplierRatio=Math.max(maxMultiplierRatio,q);ck(q<=3,"multiplier")}
 for(const n of [32,64,128,256,512,1024]){
  const L=Math.log(n),H=2*n+1;let picked=0;
  for(let t=n*n+1;t<(n+1)**2&&picked<25;t++){
   let z=t,a=[],e=[];for(const p of pr){if(p*p>z)break;if(z%p===0){let k=0;while(z%p===0){z/=p;k++}a.push(Math.log(p)/L);e.push(k)}}if(z>1){a.push(Math.log(z)/L);e.push(1)}
   const r=e.filter(j=>j%2).length;if(r<2||r%2)continue;picked++;physical++;repeated+=+e.some(j=>j>1);
   const tau=e.reduce((v,j)=>v*(j+1),1),mass=e.reduce((v,j,i)=>v+j*a[i],0),sg=r%4===2?-1:1;
   let terms=[];function rec(i,s,v){if(i===e.length){terms.push([mass-2*s,v]);return}for(let j=0;j<=e[i];j++)rec(i+1,s+j*a[i],v*(j%2?-1:1))}rec(0,0,1);
   const exact=L*terms.reduce((v,[x,s])=>v+s*Math.max(0,x),0);
   const P=u=>sg*e.reduce((v,k,i)=>{let z=0;for(let j=0;j<=k;j++)z+=(j%2?-1:1)*(k%2?Math.sin((k-2*j)*u*a[i]):Math.cos((k-2*j)*u*a[i]));return v*z},1);
   for(const u of [.01,.5,1,L,2*L,32*L]){let a1=P(u),a2=terms.reduce((s,[x,v])=>s+v*Math.cos(u*x),0);ck(Math.abs(a1-a2)<1e-8*tau,"phase");phaseChecks++}
   const U=512, N=32768;
   const raw=-L/Math.PI*mid(u=>P(u)/u**2,0,U,N), tail=L*tau/(Math.PI*U);
   maxTailRatio=Math.max(maxTailRatio,Math.abs(raw-exact)/tail);
   ck(Math.abs(raw-exact)<=tail+1e-5,"exact Fourier tail numerical");
   for(const T of [L,L**1.5,2*L**1.5]){
    const band=-L/Math.PI*mid(u=>phi(u/T)*P(u)/u**2,0,T,2048);
    const envelope=L/Math.PI*(mid(u=>Math.abs(1-phi(u/T))*Math.abs(P(u))/u**2,0,T,2048)+mid(u=>Math.abs(P(u))/u**2,T,U,N)+tau/U);
    maxBracketRatio=Math.max(maxBracketRatio,Math.abs(exact-band)/envelope);
    ck(Math.abs(exact-band)<=envelope+1e-5,"spectral error triangle numerical");integrals++
   }
  }
 }
 return {primeTests,maxLowDiff,maxHighExcess,maxPeriodicDiff,physical,repeated,phaseChecks,integrals,maxTailRatio,maxBracketRatio,maxMultiplierRatio};
};
console.log(JSON.stringify(run(),null,2));
