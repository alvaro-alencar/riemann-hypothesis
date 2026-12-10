/* Exact finite tests and illustrative floating-point diagnostics. Run: node growing_roughness_test.js */
function run() {
  const assert=(v,msg)=>{if(!v)throw Error(msg)};
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const primes=N=>{let a=new Uint8Array(N+1);let ps=[];for(let p=2;p<=N;p++)if(!a[p]){ps.push(p);for(let j=p*p;j<=N;j+=p)a[j]=1}return ps};
  const factor=(k,ps)=>{let f=[];for(const p of ps){if(p*p>k)break;let e=0;while(k%p===0){k/=p;e++}if(e)f.push([p,e])}if(k>1)f.push([k,1]);return f};
  const lambda=f=>f.reduce((s,[p,e])=>s*(e%2?-1:1),1);
  const divisors=f=>{let v=[[1,1,0]];for(const [p,e] of f){let next=[];for(const [d,s] of v)for(let j=0;j<=e;j++)next.push([d*p**j,s*(j%2?-1:1),0]);v=next}return v};
  const valuation=(d,p)=>{let e=0;while(d%p===0){d/=p;e++}return e};
  const A=(f,ell)=>{let t=f.reduce((r,[p,e])=>r*p**e,1),L=f.reduce((r,[p,e])=>r+e*ell(p),0),s=0;for(const [d,sgn] of divisors(f))if(d*d<t)s+=sgn*(L-2*f.reduce((r,[p])=>r+valuation(d,p)*ell(p),0));return s};
  const C=(f,ell)=>{let t=f.reduce((r,[p,e])=>r*p**e,1),L=f.reduce((r,[p,e])=>r+e*ell(p),0),s=0;for(const [d,sgn] of divisors(f))if(d*d<t){let weight=1,ld=0;for(const [p,e] of f){const j=valuation(d,p);if(j>0&&j<e)weight*=2;ld+=j*ell(p)}s+=sgn*weight*(L-2*ld)}return s};
  const squarefree=(ps)=>{let v=[[1,1]];for(const p of ps)v=v.concat(v.map(([d,s])=>[d*p,-s]));return v};
  const correctedByInversion=(f,ell)=>{const eligible=f.filter(([p,e])=>e>=2).map(([p])=>p);return squarefree(eligible).reduce((s,[a,mu])=>s+mu*A(f.map(([p,e])=>[p,e-2*(a%p===0?1:0)]).filter(([p,e])=>e>0),ell),0)};
  const segment=n=>{const X=n*n,H=2*n+1,rem=Array.from({length:H-1},(_,i)=>X+i+1),fs=rem.map(()=>[]);for(const p of primes(n+1))for(let l=Math.ceil((X+1)/p)*p;l<X+H;l+=p){let i=l-X-1,e=0;while(rem[i]%p===0){rem[i]/=p;e++}if(e)fs[i].push([p,e])}for(let i=0;i<rem.length;i++)if(rem[i]>1)fs[i].push([rem[i],1]);return fs};
  const tests=[];const test=(name,fn)=>{fn();tests.push(name)};
  const ps=primes(100);
  test("inversao e projecao exatas ate 4000",()=>{const ell=p=>1+p%13;for(let t=1;t<=4000;t++){const f=factor(t,ps),c=C(f,ell);assert(c===correctedByInversion(f,ell),"inversao "+t);if(Math.floor(Math.sqrt(t))**2!==t){const target=f.length===1?ell(f[0][0]):0;assert((lambda(f)===-1?c:0)===target,"projecao "+t)}}});
  test("identidade de lambda_Q com convolucao finita",()=>{for(const Q of [1,12,30,210,2310]){const ds=squarefree(factor(Q,ps).map(([p])=>p));for(let t=1;t<=2000;t++){const l=lambda(factor(t,ps));const r=ds.reduce((s,[d])=>s+(t%d===0?lambda(factor(t/d,ps)):0),0);assert(l*(gcd(t,Q)===1?1:0)===r,"lambda_Q")}}});
  test("inclusao-exclusao no intervalo reescalado",()=>{for(const n of [20,31,47,53])for(let a=1;a<=4;a++)for(const Q of [6,30,210]){const X=n*n,H=2*n+1,b=X+H,ds=squarefree(factor(Q,ps).map(([p])=>p));for(let d=1;d<=Math.floor(n/a);d++){let direct=0,expanded=0;const lo=Math.floor(X/(a*a*d))+1,hi=Math.floor((b-1)/(a*a*d));for(let m=lo;m<=hi;m++)if(gcd(m,Q)===1){const u=a*a*d*m-X;direct+=u*u*(H-u)**2}for(const [e,mu] of ds)for(let j=Math.ceil(lo/e);j<=Math.floor(hi/e);j++){const u=a*a*d*e*j-X;expanded+=mu*u*u*(H-u)**2}assert(direct===expanded,"inclusao")}}});
  test("identidade de Euler finita exata",()=>{for(const Q of [1,2,12,30,210,2310,30030]){const p=factor(Q,ps).map(([p])=>p),rad=p.reduce((a,b)=>a*BigInt(b),1n);const a=squarefree(p).reduce((s,[d,mu])=>s+BigInt(mu)*(rad/BigInt(d))**2n,0n);const b=p.reduce((s,p)=>s*(BigInt(p)**2n-1n),1n);assert(a===b,"Euler")}});
  test("normalizacao da energia e dependencias em e",()=>{for(const x of [1/32,1/8,1/2,1,2,8,32]){let sum=0;for(let h=1;h<=1000;h++)sum+=2/x**2/(1+h/x)**4;const bound=x<=1?4*x*x:2/(3*x);assert(sum<=bound,"energia")}for(const Q of [1,12,30,210,2310,30030]){const p=factor(Q,ps).map(([p])=>p);const lhs=squarefree(p).reduce((s,[d])=>s+1/Math.sqrt(d),0),rhs=p.reduce((s,p)=>s*(1+1/Math.sqrt(p)),1);assert(Math.abs(lhs-rhs)<1e-10,"produto")}}); 
  test("fatoracao segmentada",()=>{for(const n of [7,23,64,128]){const fs=segment(n);for(let i=0;i<fs.length;i++)assert(JSON.stringify(fs[i])===JSON.stringify(factor(n*n+i+1,primes(n+1))),"segmento")}});
  const rows=[];
  for(const n of [512,2048,8192,32768]){
    const H=2*n+1,fs=segment(n),zs=[1,7,13,23,47,97],sums=zs.map(z=>({z,total:0,even:0,prime:0,retained:0}));
    for(let i=0;i<fs.length;i++){
      const f=fs[i],u=(i+1)/H,w=30*u*u*(1-u)**2,c=C(f,Math.log),even=lambda(f)===1;
      for(const a of sums)if(f[0][0]>a.z){a.retained++;a.total+=w*c;if(even)a.even+=w*c;else if(f.length===1)a.prime+=w*Math.log(f[0][0])}
    }
    for(const a of sums){assert(Math.abs(a.total-a.even-a.prime)<1e-6*H,"soma numerica");rows.push({n,z:a.z,retained:a.retained,total:a.total/H,even:a.even/H,odd:a.prime/H})}
  }
  return {tests,rows};
}
console.log(JSON.stringify(run(), null, 2));
