function run(){
  const assert=(v,m)=>{if(!v)throw Error(m)};
  const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
  const prod=a=>a.reduce((x,y)=>x*BigInt(y),1n);
  const sqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}};
  let seed=950311;
  const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
  let vectors=0,weightTerms=0,nonzeroVectors=0,balancedSubsets=0,physical=0,physicalTerms=0,physicalNonzero=0,anchorCases=0,anchorWitnesses=0,compositeBoth=0,floorCases=0,floorTerms=0,roughCases=0,roughPairs=0,momentCases=0,momentTerms=0;
  function weight(w){
    const r=w.length,T=w.reduce((a,b)=>a+b,0),d=w[0]+w[1],L=T-d;
    let A=0;
    for(let mask=0;mask<(1<<r);mask++){let x=T;for(let i=0;i<r;i++)if(mask>>i&1)x-=2*w[i];A+=(-1)**pop(mask)*Math.max(x,0);weightTerms++}
    let trap=0,good=0;
    for(let mask=0;mask<(1<<(r-2));mask++){let x=L;for(let i=2;i<r;i++)if(mask>>(i-2)&1)x-=2*w[i];const tau=Math.max(0,Math.min(2*w[0],d-Math.abs(x)));trap+=(-1)**pop(mask)*tau;if(tau>0){good++;balancedSubsets++}}
    assert(A===trap,"trapezoid identity");if(A!==0){nonzeroVectors++;assert(good>0,"weight support")}vectors++;
  }
  function enumerate(r,hi,w=[],lo=1){if(w.length===r){weight(w);return}for(let i=lo;i<=hi;i++)enumerate(r,hi,[...w,i],i)}
  for(const [r,hi] of [[4,10],[6,8],[8,6],[10,5]]){enumerate(r,hi);for(let j=0;j<130;j++)weight(Array.from({length:r},()=>1+rand(80)).sort((a,b)=>a-b))}
  function primes(N){const s=new Uint8Array(N+1),out=[];for(let p=2;p<=N;p++)if(!s[p]){out.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)s[j]=1}return out}
  const ps=primes(160000),small=ps.slice(0,12),big=ps.filter(p=>p>70000);
  function testPhysical(p){
    const r=p.length,t=prod(p),n=sqrt(t),d=BigInt(p[0])*BigInt(p[1]),ex=Array(r).fill(0);
    for(let mask=0;mask<(1<<r);mask++){
      let h=1n;for(let i=0;i<r;i++)if(mask>>i&1)h*=BigInt(p[i]);physicalTerms++;
      if(h*h<t){const sign=(-1)**pop(mask);for(let i=0;i<r;i++)ex[i]+=sign*(mask>>i&1?-1:1)}
    }
    const nz=ex.some(x=>x!==0);physical++;if(!nz)return;physicalNonzero++;
    const witnesses=[];
    for(let mask=0;mask<(1<<(r-2));mask++){
      let U=1n;for(let i=2;i<r;i++)if(mask>>(i-2)&1)U*=BigInt(p[i]);
      const V=t/(d*U);
      if(U<d*V&&V<d*U){
        assert(U*U<t&&V*V<t&&d*d*U*U>t&&d*d*V*V>t,"physical band");
        witnesses.push({mask,U,V});
      }
    }
    assert(witnesses.length>0,"physical support");
    for(let s=2;s<=r-1;s++){
      const E=prod(p.slice(0,s));if(n<=d*E)continue;
      assert(s<=r-2,"at least two large factors");anchorCases++;
      for(const {mask,U,V} of witnesses){
        let a=1n;for(let i=2;i<s;i++)if(mask>>(i-2)&1)a*=BigInt(p[i]);
        const b=E/(d*a),u=U/a,v=V/b;
        assert(U%a===0n&&V%b===0n&&u>1n&&v>1n&&E*u*v===t,"rough split");
        for(let i=0;i<s;i++){const q=BigInt(p[i]);assert(u%q!==0n&&v%q!==0n,"all small primes excluded")}
        assert(d*a*u>n&&a*u<=n+1n,"band after anchoring");
        anchorWitnesses++;
        const c=pop(mask>>Math.max(0,s-2));if(c>=2&&r-s-c>=2)compositeBoth++;
      }
    }
  }
  for(let r=4;r<=10;r+=2){
    for(let s=2;s<=r-2;s++)for(let j=0;j<26;j++){
      const set=new Set();while(set.size<r-s)set.add(big[rand(big.length)]);
      testPhysical([...small.slice(0,s),...[...set].sort((a,b)=>a-b)]);
    }
    for(let j=0;j<45;j++){const set=new Set();while(set.size<r)set.add(ps[rand(ps.length)]);testPhysical([...set].sort((a,b)=>a-b))}
  }
  assert(compositeBoth>0,"need examples with two composite blocks");
  // Exact rational endpoints, separate divisibility and rough-pair inclusion-exclusion.
  for(let j=0;j<240;j++){
    const d=6,a=[1,5,7,35][rand(4)],b=[1,11,13][rand(3)],E=d*a*b;
    const n=500+rand(4000),N=n+1,X=n*n,H=2*n+1,Y1=X+rand(H),Y2=Y1+rand(X+H-Y1+1);
    const l1=1+rand(12),l2=1+rand(12),lo=Math.floor(n/(d*a))+1,hi=Math.floor(N/a);
    let floors=0,direct=0;
    for(let u=lo;u<=hi;u++)if(u%l1===0){
      const den=E*u*l2;floors+=Math.floor(Y2/den)-Math.floor(Y1/den);
      for(let v=1;E*u*v<=Y2;v++)if(v%l2===0&&E*u*v>Y1)direct++;
      floorTerms++;
    }
    assert(floors===direct,"floor counts");floorCases++;
    const cut=[2,3,5,7][rand(4)],qs=small.filter(p=>p<=cut);
    let naive=0,ie=0;
    for(let u=lo;u<=hi;u++)for(let v=Math.floor(Y1/(E*u))+1;v<=Math.floor(Y2/(E*u));v++){
      if(qs.every(q=>(u*v)%q!==0))naive++;
      let x=0;for(let mask=0;mask<(1<<qs.length);mask++){let h=1;for(let k=0;k<qs.length;k++)if(mask>>k&1)h*=qs[k];if((u*v)%h===0)x+=(-1)**pop(mask)}
      assert(x===(qs.every(q=>(u*v)%q!==0)?1:0),"rough inclusion");ie+=x;roughPairs++;
    }
    assert(naive===ie,"rough count");roughCases++;
  }
  // Independent exact finite moment identity with positive integer masses.
  for(let j=0;j<180;j++){
    const w=Array.from({length:10},()=>1+rand(200)).sort((a,b)=>a-b),mass=w.map(()=>BigInt(1+rand(13)));
    const delta=1+rand(200);let first=0n;
    for(let i=0;i<w.length;i++)if(w[i]<=delta)first+=BigInt(w[i])*mass[i];
    for(let s=2;s<=7;s++){
      let T=0n,M=0n,second=0n;
      for(let mask=1;mask<(1<<w.length);mask++){
        const k=pop(mask);if(k!==s&&k!==s-1)continue;
        const ids=[];let v=1n;for(let i=0;i<w.length;i++)if(mask>>i&1){ids.push(i);v*=mass[i]}
        if(k===s-1)M+=BigInt(w[ids[0]])*v;
        else if(w[ids[0]]<=delta){T+=BigInt(w[ids[0]]*(w[ids[0]]+w[ids[1]]))*v;second+=BigInt(w[ids[0]]*w[ids[1]])*v}
        momentTerms++;
      }
      assert(T<=2n*second&&second<=first*M,"two-minimum moment");momentCases++;
    }
  }
  return {vectors,weightTerms,nonzeroVectors,balancedSubsets,physical,physicalTerms,physicalNonzero,anchorCases,anchorWitnesses,compositeBoth,floorCases,floorTerms,roughCases,roughPairs,momentCases,momentTerms};
}
console.log(JSON.stringify(run(),null,2));
