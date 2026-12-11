function run(){
  const assert=(b,msg)=>{if(!b)throw Error(msg)};
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const gcdb=(a,b)=>{while(b!==0n){[a,b]=[b,a%b]}return a};
  const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}return n>1?-s:s};
  const divisors=n=>{let a=[];for(let d=1;d*d<=n;d++)if(n%d===0){a.push(d);if(d*d!==n)a.push(n/d)}return a.sort((a,b)=>a-b)};
  const primeFactors=n=>divisors(n).filter(p=>p>1&&divisors(p).length===2);
  const add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
  const energy=m=>[...m].reduce((s,[d,c])=>s+BigInt(d)*c*c,0n);
  function setup(M,T){
    const ps=primeFactors(M), E=ps.reduce((s,p)=>s*p,1), es=divisors(E);
    const as=Array.from({length:T},(_,i)=>i+1).filter(a=>mu(a)&&gcd(a,M)===1);
    const DA=as.reduce((s,a)=>{let b=BigInt(a*a);return s/gcdb(s,b)*b},1n);
    const DE=BigInt(E), D=DA*DE, A=new Map(), B=new Map(), C=new Map(), pairs=[];
    for(const a of as)for(const d of divisors(a*a))add(A,d,BigInt(mu(a))*DA/BigInt(a*a));
    for(const e of es)for(const d of divisors(e))add(B,d,BigInt(mu(e))*DE/BigInt(e));
    for(const a of as)for(const e of es){
      const b=a*a*e,c=BigInt(mu(a)*mu(e))*D/BigInt(b);
      pairs.push([b,c]);for(const d of divisors(b))add(C,d,c);
    }
    return {ps,E,es,as,DA,DE,D,A,B,C,pairs};
  }
  let factorCases=0,denominators=0,energyCases=0,frequencyCases=0,frequencies=0,varianceCases=0;
  for(const M of [1,2,6,12,30,210,385])for(const T of [1,4,8,12]){
    const {ps,as,DA,DE,A,B,C}=setup(M,T);
    for(const [d,c] of C){
      let de=d;while(gcd(de,M)!==1)de/=gcd(de,M);const da=de;de=d/da;
      assert(c===(A.get(da)||0n)*(B.get(de)||0n),"factorization");
      denominators++;
    }
    for(const [da,a] of A)for(const [de,b] of B)assert(C.get(da*de)===a*b,"cartesian support");
    factorCases++;
    const local=ps.reduce((s,p)=>s*BigInt(p*p-p+1),1n);
    assert(energy(B)===local,"local energy product");
    assert(energy(C)===energy(A)*energy(B),"joint energy");
    let bound=0n;
    for(const a of as)for(const ap of as){
      const g=gcd(a,ap);
      const sigma=divisors(g*g).reduce((s,d)=>s+BigInt(d),0n);
      bound+=(DA/BigInt(a*a))*(DA/BigInt(ap*ap))*sigma;
    }
    assert(energy(A)<=bound,"absolute square energy upper bound");
    energyCases++;
  }
  for(const M of [1,2,6,30])for(const T of [1,4,6]){
    const {C,pairs}=setup(M,T), modes=new Map();
    for(const [b,c] of pairs)for(let h=1;h<=Math.floor(b/3);h++){
      const g=gcd(h,b);add(modes,`${h/g}/${b/g}`,c);
    }
    for(const [d,c] of C)for(let j=1;j<=Math.floor(d/3);j++)if(gcd(j,d)===1){
      assert(modes.get(`${j}/${d}`)===c,"common rational cutoff");frequencies++;
    }
    for(const [r,c] of modes)assert(C.get(Number(r.split("/")[1]))===c,"reverse modes");
    frequencyCases++;
  }
  const cut=setup(2,1);
  assert(cut.C.get(1)===1n&&cut.D===2n,"full r=1 coefficient");
  assert(cut.pairs.filter(([b])=>b<=1).reduce((s,[,c])=>s+c,0n)===2n,"numerator cutoff counterexample");
  const primes=[11,13,17],D=primes.reduce((a,p)=>a*BigInt(p),1n),S=primes.reduce((a,p)=>a+D/BigInt(p),0n);
  for(const M of [1,6,30,210])for(const N of [137,1000,10000]){
    const es=divisors(primeFactors(M).reduce((s,p)=>s*p,1));
    const count=d=>es.reduce((s,e)=>s+BigInt(mu(e)*Math.floor(N/(d*e))),0n);
    let direct=0n;
    for(let u=1;u<=N;u++)if(gcd(u,M)===1){
      const w=BigInt(primes.filter(p=>u%p===0).length);
      direct+=(D*w-S)**2n;
    }
    let w1=0n,w2=0n;
    for(const p of primes){w1+=count(p);for(const q of primes)w2+=count(p===q?p:p*q)}
    assert(direct===D*D*w2-2n*D*S*w1+S*S*count(1),"restricted variance");
    varianceCases++;
  }
  const table=[2,7,23,97,257,997].map(z=>{
    const ps=Array.from({length:z-1},(_,i)=>i+2).filter(p=>primeFactors(p).length===1&&mu(p)===-1&&divisors(p).length===2);
    let B=1,J=1,rho=1;for(const p of ps){B*=1-1/p+1/(p*p);J*=1+3/p;rho*=1-1/p}
    return {z,B,J,rho};
  });
  return {groups:5,factorCases,denominators,energyCases,frequencyCases,frequencies,varianceCases,table};
}
console.log(JSON.stringify(run(), null, 2));
