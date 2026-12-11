// Finite exact checks; do not certify asymptotic estimates.
function run(){
  const assert=(b,m)=>{if(!b)throw Error(m)};
  const pop=x=>{let n=0;while(x){n+=x&1;x>>>=1}return n};
  const prod=a=>a.reduce((x,y)=>x*y,1n);
  const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
  let states=0,energyCases=0,momentCases=0,cutCases=0;
  for(const [ps,blocks,ks] of [
    [[2,3,5,7,11,13],[[4,5],[2,3],[0,1]],[0,2,4]],
    [[2,3,5,7,11,13,17,19],[[4,5,6,7],[2,3],[0,1]],[2,2,4]],
    [[2,3,5,7,11,13,17,19,23,29],[[6,7,8,9],[3,4,5],[0,1,2]],[2,2,4]],
    [[2,3,5,7,11,13],[[0,1,2],[3,4,5]],[0,0]]
  ]){
    const M=1<<ps.length,Q=prod(ps.map(BigInt)),ds=Array.from({length:M},(_,m)=>prod(ps.filter((p,i)=>m>>i&1).map(BigInt)));
    const bm=blocks.map(b=>b.reduce((s,i)=>s|(1<<i),0));
    const U=new Array(M).fill(0n),G=new Array(M).fill(0n);
    for(let m=0;m<M;m++){
      const ns=bm.map(b=>pop(b&m));
      if(ns.every((r,j)=>r<=ks[j]))U[m]=pop(m)%2?-1n:1n;
      if(ns.filter((r,j)=>r===ks[j]+1).length===1&&ns.every((r,j)=>r<=ks[j]+1))G[m]=1n;
    }
    function value(co,m){let s=0n;for(let d=m;;d=(d-1)&m){s+=co[d];if(!d)break}return s}
    let EU=0n,EG=0n;
    const EI=new Array(ps.length).fill(0n);
    for(let m=0;m<M;m++){
      const u=value(U,m),gap=value(G,m),rough=m===0?1n:0n;
      assert(u>=rough&&gap>=u-rough,"pointwise gap");
      const weight=prod(ps.filter((p,i)=>!(m>>i&1)).map(p=>BigInt(p-1)));
      EU+=u*weight;EG+=gap*weight;
      for(let i=0;i<ps.length;i++)if(m>>i&1)EI[i]+=u*weight;
      states++;
    }
    assert(EU===U.reduce((s,a,m)=>s+a*Q/ds[m],0n),"mean U");
    assert(EG===G.reduce((s,a,m)=>s+a*Q/ds[m],0n),"mean gap");
    for(let i=0;i<ps.length;i++){
      const B=U.reduce((s,a,m)=>s+((m>>i&1)?a*Q/ds[m]:0n),0n);
      assert(BigInt(ps[i]-1)*B===BigInt(ps[i])*EI[i]-EU,"signed moment identity");
      assert(BigInt(ps[i]-1)*B>=-EU,"lower moment bound");momentCases++;
    }
    const alpha=Array.from({length:M},(_,d)=>U.reduce((s,a,m)=>s+((m&d)===d?a*Q/ds[m]:0n),0n));
    const E=alpha.reduce((s,a,d)=>s+ds[d]*a*a,0n);
    let Eprod=1n;
    for(let j=0;j<bm.length;j++){
      const b=bm[j],qb=ds[b];let energy=0n;
      for(let d=b;;d=(d-1)&b){
        let a=0n;for(let m=b;;m=(m-1)&b){if((m&d)===d&&pop(m)<=ks[j])a+=(pop(m)%2?-1n:1n)*qb/ds[m];if(!m)break}
        energy+=ds[d]*a*a;if(!d)break;
      }Eprod*=energy;
    }
    assert(E===Eprod,"block energy factorization");energyCases++;
  }
  for(let K=1;K<=20;K++)for(let J=0;J<20;J++){
    const scale=2n**BigInt(J);
    let v=0n;for(let j=0;j<=J;j++)v+=BigInt(2*(K+j)+1)*2n**BigInt(J-j);
    assert(v<=BigInt(4*K+6)*scale,"divisor budget");cutCases++;
  }
  // Exact discretization: C_j = coefficient of exp(sum_{1<=k<m} x^k/k).
  // Scale coefficients by j!, so recurrence uses falling factorials.
  for(const m of [2,3,5,8,12]){
    const N=40, fac=[1n];for(let j=1;j<=N;j++)fac.push(fac[j-1]*BigInt(j));
    const a=[1n],C=[1n],P=[1n];
    for(let j=1;j<=N;j++){
      let v=0n;for(let k=m;k<=j;k++)v-=fac[j-1]/fac[j-k]*a[j-k];
      a.push(v);C.push(BigInt(j)*C[j-1]+v);
      let t=0n;for(let k=1;k<=Math.min(j,m-1);k++)t+=fac[j-1]/fac[j-k]*P[j-k];
      P.push(t);assert(C[j]===t&&t>=0n,"Dickman discrete cumulative");
    }
  }
  return {groups:5,states,energyCases,momentCases,cutCases,dickmanCoefficients:200};
}
console.log(JSON.stringify(run(),null,2));
