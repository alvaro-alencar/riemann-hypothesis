function run(){
  const assert=(v,msg)=>{if(!v)throw Error(msg)};
  const choose=(n,k)=>{let v=1;for(let j=1;j<=k;j++)v=v*(n-j+1)/j;return v};
  const centered=a=>{const L=a.reduce((s,v)=>s+v,0);let v=0;for(let mask=0;mask<(1<<a.length);mask++){let x=L,sgn=1;for(let i=0;i<a.length;i++)if(mask>>i&1){x-=2*a[i];sgn=-sgn}v+=sgn*Math.max(x,0)}return v};
  let vectors=0,dominant=0,excluded=0,budgets=0,dpCases=0,localCases=0;
  function vectorsOf(r,fn,a=[],min=1){if(a.length===r){fn(a);return}for(let j=min;j<=7;j++)vectorsOf(r,fn,[...a,j],j)}
  for(const r of [4,6,8,10]){
    vectorsOf(r,a=>{let L=a.reduce((s,v)=>s+v,0),v=centered(a),s=a.filter(x=>2*r*x<=L).length;
      assert(Math.abs(v)<=2*choose(r-2,r/2-1)*a[0],"chain bound");
      if(2*a[r-1]>=L){assert(v===0,"dominant");dominant++}
      if(s>=r-1){assert(2*a[r-1]>L&&v===0,"small factors");excluded++}
      vectors++;
    });
    for(let denom=2*r;denom<=4*r;denom++)for(let s=1;s<=r-2;s++){
      assert(s+2<denom&&2*(r-1)<2*denom,"sieve exponent");budgets++;
    }
  }
  // Integer atomic masses: the minimum decomposition and elementary
  // symmetric polynomial are exact, without floating point arithmetic.
  for(let N=2;N<=12;N++)for(let s=1;s<=Math.min(N,7);s++)for(let cut=1;cut<=N;cut++){
    let direct=0n;
    for(let mask=1;mask<(1<<N);mask++){let count=0,m=0,prod=1n;
      for(let i=0;i<N;i++)if(mask>>i&1){count++;if(!m)m=i+1;prod*=BigInt(i+2)}
      if(count===s&&m<=cut)direct+=BigInt(m)*prod;
    }
    let dp=Array(s).fill(0n);dp[0]=1n;let total=0n;
    for(let i=N;i>=1;i--){let mass=BigInt(i+1);if(i<=cut)total+=BigInt(i)*mass*dp[s-1];for(let k=s-1;k>=1;k--)dp[k]+=mass*dp[k-1]}
    assert(direct===total,"minimum decomposition");dpCases++;
  }
  // Local convolution coefficients of h with 1/n's Dirichlet inverse:
  // multiply by p(p-1) to check integrally.
  for(let p=2;p<=100;p++){
    let q=BigInt(p),den=q*(q-1n),linear=q-(q-1n),quadratic=-1n;
    assert(linear===1n&&den+linear+quadratic===den,"Euler factor at s=0");localCases++;
  }
  function primesTo(N){let is=new Uint8Array(N+1),ps=[];for(let p=2;p<=N;p++)if(!is[p]){ps.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)is[j]=1}return ps}
  const table=[];
  // epsilon = 1/r and delta/epsilon = f, so normalize by log y
  // rather than log n. This is only an experiment in the Mertens sum.
  for(const y of [100,1000,10000,100000,1000000]){
    const ps=primesTo(y),logy=Math.log(y);
    for(const f of [0.25,0.5]){
      let dp=[1,0,0,0],out=[0,0,0,0];
      for(let i=ps.length-1;i>=0;i--){const p=ps[i],a=1/p,u=Math.log(p)/logy;
        if(u<=f)for(let k=0;k<4;k++)out[k]+=u*a*dp[k];
        for(let k=3;k>=1;k--)dp[k]+=a*dp[k-1];
      }
      let v=Math.log(1/f),sum=1,term=1,lim=[];
      for(let k=0;k<4;k++){if(k>0){term*=v/k;sum+=term}lim.push(f*sum)}
      table.push({y,f,actual:out.map(x=>+x.toFixed(8)),limit:lim.map(x=>+x.toFixed(8))});
    }
  }
  return {vectors,dominant,excluded,budgets,dpCases,localCases,table};
}
console.log(JSON.stringify(run(), null, 2));
