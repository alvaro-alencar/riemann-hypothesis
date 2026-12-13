// Etapa 108. Exact finite projector and square-split checks.
// Run with Node.js: node odd_kernel_square_split_test.js
function run() {
  const limit=100000, spf=new Int32Array(limit+1);
  for(let p=2;p<=limit;p++)if(!spf[p])for(let j=p;j<=limit;j+=p)if(!spf[j])spf[j]=p;
  function factors(t){let f=[];while(t>1){let p=spf[t],e=0;do{t/=p;e++}while(t%p===0);f.push([p,e])}return f}
  function divisors(t){let ds=[1];for(const [p,e] of factors(t)){let old=ds.slice(),z=1;for(let i=1;i<=e;i++){z*=p;for(const d of old)ds.push(d*z)}}return ds}
  const lam=t=>factors(t).reduce((s,[p,e])=>e%2?-s:s,1);
  const squarefree=t=>factors(t).every(([p,e])=>e===1);
  const parts=t=>{let a=1,b=1;for(const [p,e] of factors(t)){a*=p**Math.floor(e/2);if(e%2)b*=p}return [a,b]};
  const expAt=(t,p)=>{let e=0;while(t%p===0){t/=p;e++}return e};
  const gcd=(a,b)=>{while(b){let r=a%b;a=b;b=r}return a};
  const check=(x,msg)=>{if(!x)throw Error(msg)};
  function mul(r,num,den,sign){num=BigInt(num);den=BigInt(den);if(sign<0)[num,den]=[den,num];r[0]*=num;r[1]*=den}
  function equal(a,b){return a[0]*b[1]===a[1]*b[0]}
  function trap(p,q,U,V){let lo=Math.min(U,V),hi=Math.max(U,V),num=p*q*lo,den=hi;if(num<=den)return [1,1];if(num>=p*p*den)return [p*p,1];return [num,den]}
  let eligible=0,even=0,odd=0,repeated=0,repeatedNonzero=0,witnesses=0,reconstructed=0,layerChecks=0,excludedOverlap=0;
  for(let t=2;t<=limit;t++){
    const [a,b]=parts(t), odds=factors(b).map(x=>x[0]);
    if(odds.length<2)continue;
    eligible++;let p=odds[0],q=odds[1],d=p*q,ds=divisors(t),direct=[1n,1n],grouped=[1n,1n],seen=new Set(),pairs=new Set(),trips=new Set();
    if(lam(t)===1){even++;for(const D of ds)if(D*D<t)mul(direct,t,D*D,lam(D))}else odd++;
    for(const U of divisors(t/d)){
      const V=t/d/U;
      if(expAt(U,p)%2||expAt(U,q)%2)continue;
      for(const D of [U,p*U,q*U,d*U]){check(!seen.has(D),"duplicate divisor "+t);seen.add(D)}
      const [u,U0]=parts(U),[v,V0]=parts(V),g=gcd(U0,V0),U1=U0/g,V1=V0/g;
      check(g*u*v===a && U1*V1===b/d && gcd(g,b)===1,"square split "+t);
      check(squarefree(U1*V1)&&factors(U1*V1).every(([r])=>r>q),"rough split "+t);
      pairs.add(U);let [num,den]=trap(p,q,U,V);mul(grouped,num,den,lam(V));witnesses++;
      for(const k of [1,2,p,p*p]){
        const lhs=num>k*den;
        const vv=BigInt(V1)*BigInt(g)*BigInt(v)**2n;
        const exact=k<p*p && vv*vv*BigInt(d*d)>BigInt(t*k) && vv*vv*BigInt(k)<BigInt(t);
        check(lhs===exact,"layer "+t+" "+k);layerChecks++;
      }
    }
    check(seen.size===ds.length && equal(direct,grouped),"projector "+t);
    if(a>1){repeated++;if(direct[0]!==direct[1])repeatedNonzero++}
    for(const g of divisors(a))if(squarefree(g)){
      if(gcd(g,b)>1){excludedOverlap++;continue}
      for(const u of divisors(a/g)){let v=a/g/u;for(const U1 of divisors(b/d)){
        const U=g*u*u*U1;
        check(!trips.has(U)&&pairs.has(U),"inverse "+t);
        trips.add(U);reconstructed++;
      }}
    }
    check(trips.size===pairs.size,"inverse size "+t);
  }
  return {limit,eligible,even,odd,repeated,repeatedNonzero,witnesses,reconstructed,layerChecks,excludedOverlap};
}
console.log(JSON.stringify(run(),null,2));
