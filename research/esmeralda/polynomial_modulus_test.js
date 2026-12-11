// Finite exact checks only. No certification of asymptotic estimates or Legendre.
function run(){
  function assert(ok,msg){if(!ok)throw Error(msg)}
  function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
  function factors(n){const f=[];for(let p=2;p*p<=n;p++)if(n%p===0){let k=0;while(n%p===0){n/=p;k++}f.push([p,k])}if(n>1)f.push([n,1]);return f}
  function rad(n){return factors(n).reduce((s,[p])=>s*p,1)}
  function mu(n){const f=factors(n);return f.some(([p,k])=>k>1)?0:(f.length%2?-1:1)}
  function divisors(n){let a=[],b=[];for(let d=1;d*d<=n;d++)if(n%d===0){a.push(d);if(d*d!==n)b.push(n/d)}return a.concat(b.reverse())}
  function primes(n){const a=new Uint8Array(n+1);a.fill(1,2);for(let p=2;p*p<=n;p++)if(a[p])for(let j=p*p;j<=n;j+=p)a[j]=0;return Array.from(a.keys()).filter(i=>a[i])}
  const add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
  function bgcd(a,b){while(b)[a,b]=[b,a%b];return a}
  function blcm(a,b){return a/bgcd(a,b)*b}
  let passed=[],configs=0,freqs=0,variances=0;
  function test(name,fn){fn();passed.push(name)}
  test("signed rational coefficients and weighted energy",()=>{
    for(const M of [1,2,4,6,12,30,210,2310,30030,510510]){
      const E=rad(M),es=divisors(E);
      for(const T of [1,5,12,25]){
        const as=Array.from({length:T},(_,i)=>i+1).filter(a=>gcd(a,M)===1&&mu(a)!==0);
        const A=as.reduce((s,a)=>blcm(s,BigInt(a*a)),1n), B=A*BigInt(E);
        const ac=new Map(),ec=new Map(),joint=new Map();
        for(const a of as)for(const d of divisors(a*a))add(ac,d,BigInt(mu(a))*A/BigInt(a*a));
        for(const e of es)for(const d of divisors(e))add(ec,d,BigInt(mu(e))*BigInt(E/e));
        for(const a of as)for(const e of es)for(const d of divisors(a*a*e))add(joint,d,BigInt(mu(a)*mu(e))*B/BigInt(a*a*e));
        const sq=m=>Array.from(m).reduce((s,[d,c])=>s+BigInt(d)*c*c,0n);
        for(const [d,c] of joint){const v=gcd(d,E);assert(c===(ac.get(d/v)||0n)*(ec.get(v)||0n),"factorization")}
        assert(sq(joint)===sq(ac)*sq(ec),"joint energy");
        assert(sq(ec)===factors(M).reduce((s,[p])=>s*BigInt((p-1)**2+p),1n),"Euler identity");
        assert(sq(ac)<=32n*A*A,"finite square part majorant");configs++;
      }
    }
  });
  test("rational cutoff is common",()=>{
    for(const M of [1,2,6,30])for(const T of [1,3,5])for(const K of [1,2]){
      const es=divisors(rad(M)),as=Array.from({length:T},(_,i)=>i+1).filter(a=>gcd(a,M)===1&&mu(a)!==0);
      const scale=as.reduce((s,a)=>blcm(s,BigInt(a*a)),1n)*BigInt(rad(M));
      const group=new Map(),byq=new Map(),byfreq=new Map();
      for(const a of as)for(const e of es){
        const b=a*a*e,c=BigInt(mu(a)*mu(e))*scale/BigInt(b);
        for(const q of divisors(b))add(byq,q,c);
        for(let h=-b*K;h<=b*K;h++)if(h){const g=gcd(Math.abs(h),b);add(group,`${h/g}/${b/g}`,c)}
      }
      for(const [q,c] of byq)for(let h=-q*K;h<=q*K;h++)if(h&&gcd(Math.abs(h),q)===1)byfreq.set(`${h}/${q}`,c);
      assert(group.size===byfreq.size,"frequency size");
      for(const [key,c] of group){assert(byfreq.get(key)===c,"frequency coefficient");freqs++}
    }
  });
  test("coprime counting and restricted variance",()=>{
    for(const M of [1,6,30,210,2310])for(const N of [57,143,513]){
      const ps=primes(31).filter(p=>gcd(p,M)===1).slice(0,4);
      const scale=ps.reduce((s,p)=>s*BigInt(p),1n),S=ps.reduce((s,p)=>s+scale/BigInt(p),0n);
      const c=d=>divisors(rad(M)).reduce((s,e)=>s+mu(e)*Math.floor(N/(e*d)),0);
      for(const d of [1,...ps,...ps.map(p=>p*p)]){let brute=0;for(let u=1;u<=N;u++)if(gcd(u,M)===1&&u%d===0)brute++;assert(c(d)===brute,"coprime count")}
      let raw=0n;for(let u=1;u<=N;u++)if(gcd(u,M)===1){const v=BigInt(ps.filter(p=>u%p===0).length)*scale-S;raw+=v*v}
      let first=0n,second=0n;
      for(const p of ps){first+=BigInt(c(p));second+=BigInt(c(p))}
      for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++)second+=2n*BigInt(c(ps[i]*ps[j]));
      assert(raw===scale*scale*second-2n*scale*S*first+S*S*BigInt(c(1)),"variance identity");variances++;
    }
  });
  test("polynomial budgets exactly",()=>{
    // all exponents have denominator 2400
    const den=2400,k=120,h=12,a=80,p0=150,p=200;
    assert(k+h<p0&&p0<p,"prime cutoff separates modes");
    const first=den/2+(2*k+h+a)/2,second=den/2+k;
    const corr=Math.max(first,second)+2*a+2*(k+h);
    assert(corr===1790&&corr+2*p===2190,"correlation exponent");
    assert(corr+2*p<den,"power saving in off diagonal");
    assert(den-2*a+k===2360&&den-h===2388,"small and large mode tails");
    assert(2*p<den-a,"variance error");
  });
  test("local density product identities",()=>{
    for(const M of [1,2,6,30,210,2310,30030]){
      const ps=factors(M).map(x=>x[0]), R=rad(M);
      const num=ps.reduce((a,p)=>a*BigInt(p-1),1n);
      const en=ps.reduce((a,p)=>a*BigInt(p*p-p+1),1n);
      assert(en>=num*BigInt(R),"E >= rho");
      const D=divisors(R).reduce((s,e)=>s+BigInt(mu(e))*BigInt(R/e),0n);
      assert(D===num,"rho identity");
    }
  });
  return {passed,configs,freqs,variances,
    exponents:{Q:"1/20",low:"1-1/30",frequency:"1/200",primeLower:"1/16",primeUpper:"1/12",nonresonant:"179/240",allPrimePairs:"73/80",smallTail:"59/60",highTail:"199/200"}};
}
console.log(JSON.stringify(run(),null,2));
