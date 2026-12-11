function run(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const lcm=(a,b)=>a/gcd(a,b)*b;
  const mu=m=>{let s=1;for(let p=2;p*p<=m;p++)if(m%p===0){m/=p;s=-s;if(m%p===0)return 0;}return m>1?-s:s};
  const primes=N=>{const v=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!v[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)v[j]=1;}return p};
  const divisors=x=>{const v=[];for(let a=1;a*a<=x;a++)if(x%a===0){v.push(a);if(a*a!==x)v.push(x/a)}return v};
  const window=n=>{
    const X=n*n,H=2*n+1,ps=primes(n),sf=new Uint8Array(H).fill(1),wn=Array.from({length:H},(_,i)=>30n*BigInt(i)**2n*BigInt(H-i)**2n);
    for(const p of ps)for(let t=(Math.floor(X/(p*p))+1)*p*p;t<X+H;t+=p*p)sf[t-X]=0;
    return {X,H,ps,sf,wn};
  };
  const tuples=(ps,n,k,z,Q,visit)=>{
    const a=[];
    function rec(d){if(a.length===k){visit(a.slice(),d);return;}for(const p of ps){if(p<=z||gcd(p,Q)!==1)continue;if(d*p>n)break;a.push(p);rec(d*p);a.pop();}}
    rec(1);
  };
  let exactFull=0,exactTrunc=0,groupChecks=0,localChecks=0,repeatChecks=0,exponentChecks=0,rectChecks=0;
  for(const n of [24,48,96,192])for(const Q of [1,6,30])for(const k of [2,3]){
    const {X,H,ps,sf,wn}=window(n),ds=new Map();
    tuples(ps,n,k,1,Q,(a,d)=>ds.set(d,(ds.get(d)||0)+1));
    const mul=d=>{let s=0n;for(let t=(Math.floor(X/d)+1)*d;t<X+H;t+=d)s+=wn[t-X];return s};
    const es=divisors(Q);
    for(const [d] of ds){
      let direct=0n,expanded=0n;
      for(let t=(Math.floor(X/d)+1)*d;t<X+H;t+=d)if(gcd(t,Q)===1&&sf[t-X])direct+=wn[t-X];
      for(let a=1;a<=n;a++)if(gcd(a,Q)===1&&mu(a))for(const e of es)if(mu(e))expanded+=BigInt(mu(a)*mu(e))*mul(lcm(d,a*a)*e);
      assert(direct===expanded,"full squarefree expansion");exactFull++;
      if(ps.some(p=>d%(p*p)===0)){assert(direct===0n,"repeated prime");repeatChecks++;}
      const T=2;if(d%2===0)continue;
      let tr=0n,ind=0n;
      for(let t=(Math.floor(X/d)+1)*d;t<X+H;t+=d)if(gcd(t,Q)===1)for(let a=1;a<=T;a++)if(t%(a*a)===0)tr+=BigInt(mu(a))*wn[t-X];
      for(let a=1;a<=T;a++)if(gcd(a,Q)===1)for(const e of es)ind+=BigInt(mu(a)*mu(e))*mul(d*a*a*e);
      assert(tr===ind,"truncated independent product");exactTrunc++;
    }
    const alpha=(p,i)=>((p+i*3)%5)-2;
    const brute=new Map(),outer=new Map(),grp=new Map();
    tuples(ps,n,k,1,Q,(a,d)=>brute.set(d,(brute.get(d)||0)+a.reduce((s,p,i)=>s*alpha(p,i),1)));
    tuples(ps,n,k-1,1,Q,(a,d)=>grp.set(d,(grp.get(d)||0)+a.reduce((s,p,i)=>s*alpha(p,i+1),1)));
    for(const p of ps)if(gcd(p,Q)===1)for(const [v,c] of grp)if(p*v<=n)outer.set(p*v,(outer.get(p*v)||0)+alpha(p,0)*c);
    assert(brute.size===outer.size&&[...brute].every(([d,c])=>outer.get(d)===c),"separable grouping");groupChecks++;
  }
  const pp=[2,3,5,7,11,13],rad=pp.reduce((s,p)=>s*p,1);
  for(const Q of [1,2,3,6,30,77,143,rad])for(const d of [1,2,3,6,10,30,77,4,12,18,25,27,125]){
    if(gcd(Q,d)!==1)continue;
    let D=1,num=1;
    for(const p of pp){
      let j=0,v=d;while(v%p===0){j++;v/=p;}
      const b=p**Math.max(2,j);D*=b;
      const local=Q%p===0?b-b/p:j===0?b-b/(p*p):j===1?b/p-b/(p*p):0;
      num*=local;
    }
    let s=0n;for(const a of divisors(rad))if(gcd(a,Q)===1)for(const e of divisors(Q))s+=BigInt(mu(a)*mu(e))*BigInt(D)/BigInt(lcm(d,a*a)*e);
    assert(s===BigInt(num),"finite Euler density");localChecks++;
  }
  // Exponents in units of 1/100000, kappa=1/20, epsilon=1/100000.
  const den=100000, kap=5000, eps=1, eta=eps/4;
  const exponents=[den-eps+eps/4,2*den/3+eps/4,den-15*eps,den-7*eps,den-kap/5+46*eps,den-eps,den-kap];
  for(const e of exponents){assert(e<den-eta,"global exponent budget");exponentChecks++;}
  assert(-den/4+kap/4+37*eps/2<-kap/2,"correlation first");exponentChecks++;
  assert(-den/4+4*eps<-kap/2,"correlation second");exponentChecks++;
  const n=128,{X,H,wn}=window(n),rect=[];
  for(const p of [2,3])for(const q of [5,7]){
    const d=p*q,r=primes(Math.floor((X+H-1)/d)).find(r=>r>d&&d*r>X&&d*r<X+H);
    assert(r!==undefined,"rectangle found");rect.push({p,q,r,t:d*r,sign:(p===2)===(q===5)?1:-1});
  }
  assert(new Set(rect.map(a=>a.t)).size===4,"rectangle distinct");rectChecks++;
  const amp=rect.reduce((s,a)=>s<wn[a.t-X]?s:wn[a.t-X],wn[rect[0].t-X]);
  let mass=0n;const first=new Map(),second=new Map();
  for(const a of rect){
    const delta=BigInt(a.sign)*amp;
    assert(amp>0n&&amp<=wn[a.t-X],"bounded perturbation");rectChecks++;
    assert(a.r>a.p*a.q&&a.t===a.p*a.q*a.r,"neutral triple");rectChecks++;
    mass+=delta;
    for(const p of [a.p,a.q])first.set(p,(first.get(p)||0n)+delta);
    second.set(a.p*a.q,(second.get(a.p*a.q)||0n)+delta);
  }
  assert(mass===0n&&[...first.values()].every(x=>x===0n),"all first marginals preserved");rectChecks++;
  assert(second.get(10)===amp&&amp>0n,"joint marginal distinguishes");rectChecks++;
  const table=[];
  for(const n of [128,512,2048,8192,32768])for(const Q of [1,30])for(const k of [2,3]){
    const {X,H,ps,sf,wn}=window(n),z=3;let measured=0,main=0,ordered=0;
    const delta=6/(Math.PI*Math.PI)*primes(Q).filter(p=>Q%p===0).reduce((s,p)=>s*p/(p+1),1);
    const norm=Number(BigInt(H)**4n);
    const counts=new Map();
    tuples(ps,n,k,z,Q,(a,d)=>{
      if(new Set(a).size!==k)return;ordered++;
      main+=H*delta*a.reduce((s,p)=>s/(p+1),1);
      if(!counts.has(d)){
        let s=0;for(let t=(Math.floor(X/d)+1)*d;t<X+H;t+=d)if(gcd(t,Q)===1&&sf[t-X])s+=Number(wn[t-X])/norm;
        counts.set(d,s);
      }
      measured+=counts.get(d);
    });
    table.push({n,Q,k,z,ordered,measured:measured/H,main:main/H,scaled:(measured-main)*Math.log(n)/H});
  }
  return {exactFull,exactTrunc,groupChecks,localChecks,repeatChecks,exponentChecks,rectChecks,rect,amp:amp.toString(),table};
}
console.log(JSON.stringify(run(), null, 2));
