function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 const N=1800, p=Array(N+1).fill(true);p[0]=p[1]=false;
 for(let i=2;i*i<=N;i++)if(p[i])for(let j=i*i;j<=N;j+=i)p[j]=false;
 const primes=p.flatMap((v,i)=>v?[i]:[]);
 // Exact weighted squarefold, with log(p) replaced by p.
 const lam=Array(N+1).fill(0n);
 for(const q of primes)for(let m=q;m<=N;m*=q)lam[m]=BigInt(q);
 let folds=0, tails=0, powers=0;
 for(let n=2;(n+1)**2<=N;n++){
   const H=2*n+1, X=n*n;
   const w=t=>30n*BigInt(t-X)**2n*BigInt(X+H-t)**2n;
   const P=Array(n+1).fill(0n);
   for(let a=1;a<=n;a++)for(let m=Math.floor(X/(a*a))+1;a*a*m<X+H;m++)P[a]+=w(a*a*m)*lam[m];
   for(const Q of [1,2,6,30,210]){
    let direct=0n,fold=0n;
    for(let t=X+1;t<X+H;t++)if(gcd(t,Q)===1)for(let a=2;a*a<=t;a++)if(t%(a*a)===0)direct+=w(t)*lam[t/(a*a)];
    for(let a=2;a<=n;a++)if(gcd(a,Q)===1)for(let m=Math.floor(X/(a*a))+1;a*a*m<X+H;m++)if(gcd(m,Q)===1)fold+=w(a*a*m)*lam[m];
    assert(direct===fold,"squarefold");folds++;
   }
   for(let A=1;A<=n;A++){
    let c=0, bound=0;
    const Y=Math.floor(n**(2/3));
    for(let a=A+1;a<=n;a++)c+=Math.floor((X+H-1)/(a*a))-Math.floor(X/(a*a));
    for(let a=A+1;a<=Y;a++)bound+=Math.ceil(H/(a*a));
    if(A<Y)bound+=Math.floor((X+H-1)/(Y+1)**2);
    else bound+=Math.floor((X+H-1)/(A+1)**2);
    assert(c<=bound,"physical tail");tails++;
   }
   for(let a=1;a<=n;a++)for(const q of primes)for(let m=q*q;m<=N;m*=q){
    if(X<a*a*m&&a*a*m<X+H){let rt=Math.round(Math.sqrt(m));assert(rt*rt!==m,"even prime powers absent");powers++}
   }
 }
 // Forward multiplicative smoothing Fubini via log-coordinate integration:
 // W(x)=30 v²(1-v)²; integrate W(x) dx/x using quadrature in log x.
 function integrate(f,l,r){if(r<=l)return 0;const steps=256;let s=f(l)+f(r);for(let i=1;i<steps;i++)s+=(i%2?4:2)*f(l+(r-l)*i/steps);return s*(r-l)/(3*steps)}
 let maxErr=0, fubiniCases=0;
 for(const n of [8,16,24,32,40])for(const a of [1,2,3])for(const k of [.05,.2,.5]){
   const X=n*n,H=2*n+1, lo=Math.log(X/(a*a)),hi=Math.log((X+H)/(a*a)),r=k/n;
   const W=u=>{let v=(a*a*Math.exp(u)-X)/H;return v>0&&v<1?30*v*v*(1-v)**2:0};
   const ps=primes.filter(q=>Math.log(q)>=lo&&Math.log(q)<=hi+r);
   let lhs=0,rhs=0;const cuts=[lo,hi];
   for(const q of ps){const t=Math.log(q);if(t>lo&&t<hi)cuts.push(t);if(t-r>lo&&t-r<hi)cuts.push(t-r);rhs+=Math.log(q)*integrate(W,Math.max(lo,t-r),Math.min(hi,t))/r}
   cuts.sort((a,b)=>a-b);
   for(let i=1;i<cuts.length;i++){const l=cuts[i-1],u=cuts[i],m=(l+u)/2;const val=ps.filter(q=>Math.log(q)>m&&Math.log(q)<=m+r).reduce((s,q)=>s+Math.log(q),0);lhs+=val*integrate(W,l,u)/r}
   maxErr=Math.max(maxErr,Math.abs(lhs-rhs));assert(Math.abs(lhs-rhs)<1e-6,"Fubini");fubiniCases++;
 }
 // Test finite envelope: common exceptional set from individual a-errors.
 let envelope=0;
 for(let n=1;n<=25;n++){
  const A=12, es=Array.from({length:A},(_,i)=>((n*(i+1)*17)%23)-11);
  let u=es.reduce((s,e)=>s+Math.abs(e),0);
  for(let Q=1;Q<=150;Q++){let v=es.reduce((s,e,i)=>s+(gcd(i+1,Q)===1?e:0),0);assert(Math.abs(v)<=u,"common envelope");envelope++}
 }
 return {folds,tails,powers,fubiniCases,maxErr,envelope};
}
console.log(JSON.stringify(run(), null, 2));
