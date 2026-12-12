function run(){
 const assert=(b,s)=>{if(!b)throw Error(s)};
 const pop=x=>{let k=0;while(x){x&=x-1;k++}return k};
 let seed=9401;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 let vectors=0,terms=0,nonzero=0,excluded=0,strictBand=0,physical=0,physicalNonzero=0,physicalExcluded=0,physicalTerms=0,physicalBands=0,floorCases=0,floorPairs=0,momentCases=0,momentSubsets=0,differenceCases=0,budgetChecks=0;
 function coef(w){let T=w.reduce((a,b)=>a+b,0),A=0;for(let mask=0;mask<1<<w.length;mask++){let u=0;for(let i=0;i<w.length;i++)if(mask>>i&1)u+=w[i];A+=(-1)**pop(mask)*Math.max(0,T-2*u);terms++}return A}
 function check(w){
  const r=w.length,T=w.reduce((a,b)=>a+b,0),S=w.slice(0,-3).reduce((a,b)=>a+b,0),[x,y,z]=w.slice(-3),A=coef(w);
  if(Math.abs(x+y-z)>=S){assert(A===0,"three largest support");excluded++}
  if(A!==0){assert(2*(x+y)<T&&2*(x+y+S)>T&&2*z<T&&2*(z+S)>T,"exact two-sided band");nonzero++;if(2*(x+y)<T&&2*(x+y+S)>T)strictBand++}
  vectors++;
 }
 function ordered(r,hi,visit,a=[],lo=1){if(a.length===r){visit(a);return}for(let j=lo;j<=hi;j++)ordered(r,hi,visit,[...a,j],j)}
 for(const [r,hi] of [[6,9],[8,6],[10,4],[12,3]])ordered(r,hi,check);
 for(const r of [6,8,10,12])for(let i=0;i<150;i++)check(Array.from({length:r},()=>1+rand(100)).sort((a,b)=>a-b));
 const obstruction=coef([1,1,1,1]);assert(obstruction!==0,"one small weight not sufficient");
 const primes=N=>{const s=new Uint8Array(N+1),a=[];for(let i=2;i<=N;i++)if(!s[i]){a.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)s[j]=1}return a};
 const ps=primes(2500);
 function isqrt(t){let x=t,y=(x+1n)/2n;while(y<x){x=y;y=(x+t/x)/2n}return x}
 function physicalCheck(p){
  const r=p.length,t=p.reduce((a,b)=>a*BigInt(b),1n),d=p.slice(0,-3).reduce((a,b)=>a*BigInt(b),1n),[c,a,b]=p.slice(-3).map(BigInt),ex=Array(r).fill(0);
  for(let mask=0;mask<1<<r;mask++){let h=1n;for(let i=0;i<r;i++)if(mask>>i&1)h*=BigInt(p[i]);if(h*h<t){const sg=(-1)**pop(mask);for(let i=0;i<r;i++)ex[i]+=sg*(mask>>i&1?-1:1)}physicalTerms++}
  // Unique factorization: exp(A)=1 iff every exponent vanishes.
  const nz=ex.some(v=>v!==0),n=isqrt(t),N=n+1n;
  if(c*a>=d*b||b>=d*c*a){assert(!nz,"physical support cancellation");physicalExcluded++}
  if(nz){assert((c*a)**2n<t&&(d*c*a)**2n>t&&b*b<t&&(d*b)**2n>t,"physical band");assert(d*c*a>n&&c*a<N&&c*c<N,"window and anchor");physicalNonzero++;physicalBands++}
  physical++;
 }
 for(const r of [6,8,10,12]){
  for(let j=0;j<50;j++){let a=new Set();while(a.size<r)a.add(ps[rand(ps.length)]);physicalCheck([...a].sort((a,b)=>a-b))}
  for(let j=0;j<15;j++){const small=ps.slice(j,j+r-1);physicalCheck([...small,ps[ps.length-1]])}
 }
 // Test floor-counting on small windows, outside the asymptotic d cutoff.
 for(let j=0;j<300;j++){
  const n=60+rand(180),d=2+rand(10),c=1+rand(Math.floor(Math.sqrt(n+1))),q1=1+rand(5),q2=1+rand(5),Y1=n*n+rand(n),Y2=Y1+1+rand(n),lo=Math.floor(n/(d*c))+1,hi=Math.floor((n+1)/c);
  let byFloors=0,brute=0;
  for(let a=lo;a<=hi;a++)if(a%q1===0){
    byFloors+=Math.floor(Y2/(d*c*a*q2))-Math.floor(Y1/(d*c*a*q2));
    for(let b=q2;b<=Math.floor(Y2/(d*c*a));b+=q2){if(d*c*a*b>Y1)brute++;floorPairs++}
  }
  assert(byFloors===brute,"exact interval floors");floorCases++;
 }
 // Test weighted symmetric sums with positive integer masses and weights.
 function fact(k){let f=1n;for(let i=2;i<=k;i++)f*=BigInt(i);return f}
 for(let j=0;j<300;j++){
  const n=5+rand(5),v=Array.from({length:n},()=>1+rand(20)).sort((a,b)=>a-b),w=Array.from({length:n},()=>BigInt(1+rand(9))),M=w.reduce((a,b)=>a+b,0n);
  let P=0n;for(let i=0;i<n;i++)for(let h=i+1;h<n;h++)P+=BigInt(v[i])*w[i]*w[h];
  for(let k=2;k<=Math.min(n,6);k++){
   let lhs=0n;
   for(let mask=0;mask<1<<n;mask++)if(pop(mask)===k){
    let sum=0,max=0,prod=1n;for(let i=0;i<n;i++)if(mask>>i&1){sum+=v[i];max=Math.max(max,v[i]);prod*=w[i]}
    lhs+=BigInt(sum-max)*prod;momentSubsets++;
   }
   assert(lhs*fact(k-2)<=P*M**BigInt(k-2),"second log moment");momentCases++;
  }
 }
 // Cauchy differencing identity for finite real sequences extended by zero.
 for(let j=0;j<250;j++){
   const n=5+rand(25),R=1+rand(n),a=Array.from({length:n},()=>BigInt(rand(17)-8)),sum=a.reduce((u,v)=>u+v,0n);
   let energy=0n,diag=a.reduce((u,v)=>u+v*v,0n),corr=BigInt(R)*diag;
   for(let h=1;h<R;h++){let c=0n;for(let i=0;i+h<n;i++)c+=a[i]*a[i+h];corr+=2n*BigInt(R-h)*c}
   for(let i=-(R-1);i<n;i++){let s=0n;for(let h=0;h<R;h++)if(i+h>=0&&i+h<n)s+=a[i+h];energy+=s*s}
   assert(energy===corr,"shift energy identity");assert(BigInt(R)**2n*sum*sum<=BigInt(n+R-1)*energy,"shift Cauchy");differenceCases++;
 }
 // Exponent budget in units of 1/10000, with constants absorbed by slack.
 const Llo=5000-1-20,Lhi=10000,Flo=10000-1-20,Fhi=10000+200,R=500,eta=100;
 for(const ok of [R>2*eta,3*Llo-R-Fhi>4*eta,R+Flo-Lhi>4*eta,200>eta,eta-20-1>70]){assert(ok,"power budget");budgetChecks++}
 return {vectors,terms,nonzero,excluded,strictBand,physical,physicalNonzero,physicalExcluded,physicalTerms,physicalBands,floorCases,floorPairs,momentCases,momentSubsets,differenceCases,budgetChecks,obstruction};
}
console.log(JSON.stringify(run(),null,2));
