function run(){
  const assert=(b,msg)=>{if(!b)throw Error(msg)};
  const C=(n,k)=>{if(k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x)};
  const pop=x=>{let r=0;while(x){x&=x-1;r++;}return r};
  const chainMap=new Map();
  function chains(N){if(chainMap.has(N))return chainMap.get(N);let a=[[0]];for(let j=0;j<N;j++){const b=1<<j,next=[];for(const c of a){next.push([...c,c[c.length-1]|b]);if(c.length>1)next.push(c.slice(0,-1).map(s=>s|b))}a=next}chainMap.set(N,a);return a}
  let chainChecks=0, integerVectors=0, integerTerms=0, chainVectorChecks=0, oldFrontierExcluded=0, opposite=0, capStrict=0, physicalVectors=0, physicalTerms=0, physicalWitnesses=0, physicalNewRegion=0;
  for(let m=3;m<=6;m++){
    const N=2*m-2,cs=chains(N),seen=new Set();
    assert(cs.length===C(N,m-1),"chain count");
    assert(cs.filter(c=>c.length>1).length===C(N,m-2),"non-singletons");
    for(const c of cs){assert(pop(c[0])+pop(c[c.length-1])===N,"symmetric");
      for(let i=0;i<c.length;i++){const s=c[i];assert(!seen.has(s),"partition");seen.add(s);if(i)assert((c[i-1]&s)===c[i-1]&&pop(s)===pop(c[i-1])+1,"saturated");chainChecks++;}
    }
    assert(seen.size===1<<N,"coverage");
  }
  function check(w){
    const r=w.length,m=r/2,N=r-2,T=w.reduce((s,v)=>s+v,0),a=w[0],b=w[1],L=T-a-b,sigma=(-1)**(m-1),B=C(N,m-2);
    const J=a+b+w.slice(m+2).reduce((s,v)=>s+v,0);
    const cap=Math.min(2*a,Math.max(0,2*J-T));
    let A=0;for(let s=0;s<(1<<r);s++){let v=0;for(let i=0;i<r;i++)if(s>>i&1)v+=w[i];A+=(-1)**pop(s)*Math.max(0,T-2*v);integerTerms++;}
    let via=0,chainOpp=0;
    for(const chain of chains(N)){
      let val=0,active=[];
      for(const s of chain){let v=0;for(let i=0;i<N;i++)if(s>>i&1)v+=w[i+2];const q=Math.max(0,Math.min(2*a,a+b-Math.abs(L-2*v)));val+=(-1)**pop(s)*q;if(q>0)active.push(s);}
      assert(active.length<=2,"active length");
      if(active.length===2)assert(pop(active[1])===pop(active[0])+1,"adjacent");
      const o=Math.max(0,-sigma*val);
      assert(o<=(chain.length===1?0:cap),"chain one-sided cap");
      via+=val;chainOpp+=o;chainVectorChecks++;
    }
    const O=Math.max(0,-sigma*A);
    assert(A===via&&O<=chainOpp&&chainOpp<=B*cap,"global inequality");
    if(J*2<=T){assert(O===0,"new sign support");if((m-1)*T>m*(2*m-1)*a)oldFrontierExcluded++;}
    if(O>0)opposite++;
    if(cap<2*a)capStrict++;
    integerVectors++;
    return A;
  }
  function ordered(r,hi,visit,a=[],lo=1){if(a.length===r){visit(a);return;}for(let v=lo;v<=hi;v++)ordered(r,hi,visit,[...a,v],v)}
  for(const [m,hi] of [[3,8],[4,7],[5,5],[6,4]])ordered(2*m,hi,check);
  let rng=1391;const rand=N=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%N};
  for(let m=3;m<=6;m++)for(let k=0;k<220;k++)check(Array.from({length:2*m},()=>1+rand(60)).sort((a,b)=>a-b));
  const counter=[1,1,1,1,1,3,3,3];const counterA=check(counter);
  assert(counterA===12&&counter[7]<=counter[6]+counter[5]&&3*counter[7]<=counter.reduce((s,v)=>s+v,0),"six-factor conditions fail at eight");
  for(let m=3;m<=6;m++){const w=[1,1,...Array(2*m-2).fill(30)];assert(check(w)===(-1)**(m-1)*2*C(2*m-2,m-1),"low rugosity example");}
  const isPrime=p=>{if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true};
  const ps=[];for(let p=2;p<=1600;p++)if(isPrime(p))ps.push(p);
  function physical(p){
    const r=p.length,m=r/2,sigma=(-1)**(m-1),B=C(r-2,m-2),a=p[0],t=p.reduce((s,v)=>s*BigInt(v),1n);
    let ex=Array(r).fill(0);
    for(let s=0;s<(1<<r);s++){
      let d=1n;for(let i=0;i<r;i++)if(s>>i&1)d*=BigInt(p[i]);physicalTerms++;
      if(d*d<t){const sg=(-1)**pop(s);for(let i=0;i<r;i++)ex[i]+=sg*(s>>i&1?-1:1);}
    }
    let num=1n,den=1n;
    for(let i=0;i<r;i++){const v=-sigma*ex[i];if(v>0)num*=BigInt(p[i])**BigInt(v);if(v<0)den*=BigInt(p[i])**BigInt(-v)}
    if(num<den){num=1n;den=1n}
    const M=p.slice(m+2).reduce((s,v)=>s*BigInt(v),BigInt(a*p[1]));
    let cn=M*M,cd=t;
    if(cn<cd){cn=1n;cd=1n}
    if(cn>BigInt(a*a)*cd){cn=BigInt(a*a);cd=1n}
    assert(num*cd**BigInt(B)<=den*cn**BigInt(B),"physical cap");
    let good=0;
    for(let s=0;s<(1<<(r-1));s++)if(pop(s)===m-2){let d=BigInt(a);for(let i=1;i<r;i++)if(s>>(i-1)&1)d*=BigInt(p[i]);if((d*BigInt(a))**2n<=t)good++;}
    assert(good>=B&&num<=den*BigInt(a)**BigInt(2*good),"EKR and coefficient per witness");
    physicalWitnesses+=good;
    if(M*M<=t&&BigInt(a)**BigInt(m*(2*m-1))<t**BigInt(m-1)){assert(num===den,"physical sign");physicalNewRegion++;}
    physicalVectors++;
  }
  for(let m=3;m<=6;m++)for(let j=0;j<44;j++){const set=new Set();while(set.size<2*m)set.add(ps[rand(ps.length)]);physical([...set].sort((a,b)=>a-b));}
  for(let m=3;m<=6;m++)physical([2,3,...ps.filter(p=>p>1000).slice(0,2*m-2)]);
  const ratios=[3,4,5,6,7,8].map(m=>({m,old:4*m/(m-1),new:4,saving:1/m}));
  return {chainChecks,integerVectors,integerTerms,chainVectorChecks,oldFrontierExcluded,opposite,capStrict,physicalVectors,physicalTerms,physicalWitnesses,physicalNewRegion,counterA,ratios};
}
console.log(JSON.stringify(run(), null, 2));
