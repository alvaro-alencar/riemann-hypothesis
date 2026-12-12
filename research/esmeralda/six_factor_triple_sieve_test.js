function run(){
  const out={integerVectors:0,negativeVectors:0,oldSupportExcluded:0,integerTriples:0,physicalWindows:0,windowIntegers:0,physicalSextuples:0,physicalNegative:0,physicalTriples:0,exactDivisorTerms:0};
  const assert=(b,m)=>{if(!b)throw Error(m)};
  function weights(a){
    const T=a.reduce((s,v)=>s+v,0); let A=0;
    for(let m=0;m<64;m++){let d=0,k=0;for(let i=0;i<6;i++)if(m>>i&1){d+=a[i];k++} A+=(k%2?-1:1)*Math.max(0,T-2*d)}
    const L=T-a[5],N=Math.max(0,-A);
    assert(N<=Math.min(4*a[0],4*Math.max(0,2*a[5]-L)),"new weighted bound");
    if(a[5]>a[3]+a[4]&&2*T>15*a[0]&&2*a[5]<=L)out.oldSupportExcluded++;
    out.integerVectors++;
    if(!N)return;
    out.negativeVectors++;
    assert(3*a[5]>T&&a[5]>a[3]+a[4],"negative support");
    for(let i=1;i<=4;i++)for(let j=i+1;j<=4;j++){
      assert(2*(a[0]+a[i]+a[j])+a[0]<T,"triple margin");
      assert(N<=Math.min(4*a[0],Math.max(0,8*T-12*(3*a[0]+a[i]+a[j]))),"triple envelope");
      out.integerTriples++;
    }
  }
  function enumerate(a){if(a.length===6){weights(a);return}for(let i=a.at(-1)||1;i<=18;i++)enumerate([...a,i])}
  enumerate([]);
  function physical(ps){
    const p=ps.map(BigInt),t=p.reduce((a,b)=>a*b,1n),L=t/p[5];let num=1n,den=1n;
    for(let m=0;m<64;m++){let d=1n,k=0;for(let i=0;i<6;i++)if(m>>i&1){d*=p[i];k++}if(d*d>=t)continue;out.exactDivisorTerms++;if(k%2){num*=d*d;den*=t}else{num*=t;den*=d*d}}
    out.physicalSextuples++;
    if(num>=den)return;
    out.physicalNegative++;
    assert(den<=num*p[0]**4n,"exact four-log bound");
    assert(den*L**4n<=num*p[5]**8n,"exact imbalance bound");
    assert(p[5]**3n>t&&p[5]>p[3]*p[4],"exact negative support");
    for(let i=1;i<=4;i++)for(let j=i+1;j<=4;j++){
      let d=p[0]*p[i]*p[j];
      assert(d*d*p[0]<t,"exact margin");
      assert(den*p[0]**36n*p[i]**12n*p[j]**12n<=num*t**8n,"exact triple envelope");
      out.physicalTriples++;
    }
  }
  function factor(t){let a=[];for(let d=2;d*d<=t;d++)if(t%d===0){t/=d;a.push(d);if(t%d===0)return []}if(t>1)a.push(t);return a}
  for(let n=200;n<=1800;n+=40){out.physicalWindows++;for(let t=n*n+1;t<(n+1)**2;t++){out.windowIntegers++;let p=factor(t);if(p.length===6)physical(p)}}
  const primes=[];for(let p=2;p<=997;p++)if(factor(p).length===1&&factor(p)[0]===p)primes.push(p);
  let seed=731;const next=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m};
  for(let k=0;k<4000;k++){let s=new Set;while(s.size<5)s.add(primes[next(15)]);let a=[...s].sort((a,b)=>a-b);let j=primes.indexOf(a[4]);a.push(primes[j+1+next(primes.length-j-1)]);physical(a)}
  assert(out.negativeVectors>0&&out.physicalNegative>0&&out.oldSupportExcluded>0,"nontrivial coverage");
  return out;
}
console.log(JSON.stringify(run()));
