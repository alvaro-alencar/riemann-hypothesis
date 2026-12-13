function run(){
  const assert=(x,m)=>{if(!x)throw Error(m)};
  const max=24000,mu=new Int8Array(max+1),spf=new Int32Array(max+1),pr=[];
  mu[1]=1;spf[1]=1;
  for(let i=2;i<=max;i++){
    if(!spf[i]){spf[i]=i;pr.push(i);mu[i]=-1}
    for(const p of pr){if(i*p>max)break;spf[i*p]=p;if(i%p===0){mu[i*p]=0;break}mu[i*p]=-mu[i]}
  }
  let identities=0,tailChecks=0,divisorTerms=0,samplingCases=0,samplingCells=0,containmentChecks=0,multiplicityChecks=0,aggregateTailChecks=0,taylorChecks=0,maxTaylorNormalizedError=0;
  for(const q of [2,3,5,7,11,19,43,97]){
    const smooth=new Uint8Array(max+1);smooth[1]=1;
    for(let v=2;v<=max;v++)smooth[v]=spf[v]<=q&&smooth[v/spf[v]];
    const full=new Int32Array(max+1),cuts=[1,7,50,500],tr=cuts.map(()=>new Int32Array(max+1)),tail=cuts.map(()=>new Int32Array(max+1));
    for(let e=1;e<=max;e++)if(smooth[e]){
      for(let v=e;v<=max;v+=e){
        const f=mu[v/e];full[v]+=f;divisorTerms++;
        for(let i=0;i<cuts.length;i++)if(e<=cuts[i])tr[i][v]+=f;else tail[i][v]++;
      }
    }
    for(let v=1;v<=max;v++){
      const rough=v===1||spf[v]>q;
      assert(full[v]===(rough?mu[v]:0),"smooth convolution");identities++;
      for(let i=0;i<cuts.length;i++){assert(Math.abs(full[v]-tr[i][v])<=tail[i][v],"tail cover");tailChecks++}
    }
  }
  let state=1012026;const rng=k=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%k};
  for(const N of [97,211,503,1021])for(const theta of [.37,.48,.65,.8]){
    const M=Math.floor(N**theta);
    for(let j=0;j<22;j++){
      const d=[6,15,35,77,143][rng(5)],U=Math.ceil(N/d)+rng(2*N-Math.ceil(N/d)+1),e=1+rng(17),D=d*U*e;
      const X=N*N/D,Y=N*M/D,H=Math.ceil(5*Y+2);
      let prev=null;
      const counts=new Map();
      for(let n=N;n<=2*N-M;n++){
        // sample cells in coordinates multiplied by 2D
        const a=2*n*n-N,b=2*n*n;
        assert(prev===null||a>prev,"disjoint cells");prev=b;
        assert(a>=N*N&&b<=8*N*N,"dyadic cover");
        assert(2*(n+M)*(n+M)<=a+2*D*H,"containment for every start in cell");
        assert(b-a===N,"exact cell length");samplingCells++;
        // product window, endpoints allowed for coverage; count each v
        const lo=Math.floor(n*n/D)+1,hi=Math.floor((n+M)*(n+M)/D);
        for(let v=lo;v<=hi;v++){
          assert(D*v>n*n&&D*v<=(n+M)*(n+M),"integer window");
          counts.set(v,(counts.get(v)||0)+1);containmentChecks++;
        }
        const r=Math.floor(1/(1-theta))+1;
        const shift=((n+M)*(n+M)-n*n)/(n*n);
        for(const frac of [0,.11,.37,.83,1]){
          const z=shift*frac;let coeff=1,poly=1,power=1;
          for(let k=1;k<=r;k++){coeff*= (1.5-k)/k;power*=z;poly+=coeff*power}
          const err=Math.abs(Math.sqrt(1+z)-poly);
          // Taylor remainder: abs binomial coefficient <= 1 on positive z.
          assert(err<=z**(r+1)+3e-12,"Taylor remainder");
          maxTaylorNormalizedError=Math.max(maxTaylorNormalizedError,err);taylorChecks++;
        }
      }
      for(const [v,c] of counts){assert(c<=M+1,"multiplicity");multiplicityChecks++}
      // sum of multiples, compared with global counting budget for any divisor
      for(const a of [1,2,3,5,7,11,13]){
        let lhs=0;for(const [v,c] of counts)if(v%a===0)lhs+=c;
        const rhs=(M+1)*Math.floor(4*N*N/(D*a));
        assert(lhs<=rhs,"aggregate tail budget");aggregateTailChecks++;
      }
      samplingCases++;
    }
  }
  return {identities,tailChecks,divisorTerms,samplingCases,samplingCells,containmentChecks,multiplicityChecks,aggregateTailChecks,taylorChecks,maxTaylorNormalizedError};
}
console.log(JSON.stringify(run(),null,2));
