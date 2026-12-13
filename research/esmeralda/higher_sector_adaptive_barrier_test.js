function run(){
  const assert=(b,m)=>{if(!b)throw Error(m)};
  const M=2000000, spf=new Uint32Array(M+1), primes=[];
  for(let x=2;x<=M;x++){
    if(!spf[x]){spf[x]=x;primes.push(x)}
    for(const p of primes){if(p>spf[x]||p*x>M)break;spf[p*x]=p}
  }
  const val=new Uint16Array(M+1),lam=new Int8Array(M+1),sf=new Uint8Array(M+1),omega=new Uint8Array(M+1),pp=new Uint32Array(M+1);
  lam[1]=1;sf[1]=1;
  for(let t=2;t<=M;t++){
    const p=spf[t], m=t/p;
    val[t]=val[m]+p.toString(2).length;lam[t]=-lam[m];
    sf[t]=sf[m]&&(m%p!==0)?1:0;
    omega[t]=omega[m]+(m%p!==0?1:0);
    pp[t]=(m===1||pp[m]===p)?p:0;
  }
  function divisors(t){
    let ds=[1];
    while(t>1){const p=spf[t];let k=0;while(t%p===0){t/=p;k++}
      const start=ds.slice();let q=1;for(let e=1;e<=k;e++){q*=p;for(const d of start)ds.push(q*d)}
    }return ds;
  }
  function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
  const masks=[1,2,3,5,6,10,15,30,42,210], rows=[];
  let windows=0,divisorChecks=0,oddChecks=0,partitionChecks=0,maskChecks=0,fullChecks=0;
  for(let n=16;n<256;n++){
    const X=n*n,Y=(n+1)**2, acc=masks.map(()=>({F:0n,P:0n,U:0n,V:0n,E:0n,S:0n,R:0n,A:0n,F2:0n,Vall:0n}));
    for(let t=X+1;t<Y;t++){
      const ds=divisors(t);let A=0,B=0,kernelOdd=0;
      for(const d of ds){if(d<=n)A+=lam[d]*(val[t]-2*val[d]);
        if(t%(d*d)===0&&pp[t/(d*d)]){const w=val[pp[t/(d*d)]];B+=w;if(d>1)kernelOdd+=w}}
      assert((lam[t]===-1?A:0)===B,"Liouville fold");divisorChecks++;
      const isprime=spf[t]===t, sem=sf[t]&&omega[t]===2, high=sf[t]&&omega[t]>=4&&lam[t]===1;
      if(sf[t]&&lam[t]===-1){assert(A===(isprime?val[t]:0),"sf odd");oddChecks++}
      if(sem){assert(A===2*val[spf[t]],"semiprime");partitionChecks++}
      let m=t, odd=0;
      while(m>1){let p=spf[m], e=0;while(m%p===0){m/=p;e++}odd+=e%2}
      const W=30n*BigInt(t-X)**2n*BigInt(Y-t)**2n, a=BigInt(A)*W;
      for(let i=0;i<masks.length;i++)if(gcd(t,masks[i])===1){
        let r=acc[i];r.A+=a;if(sf[t])r.F+=a;if(isprime)r.P+=a;
        if(sem)r.U+=a;if(high)r.V+=a;
        if(lam[t]===1){r.E+=a;if(odd===2)r.F2+=a;else if(odd>=4)r.Vall+=a}
        if(pp[t])r.S+=BigInt(val[pp[t]])*W;r.R+=BigInt(kernelOdd)*W;
      }
    }
    for(const r of acc){
      assert(r.F===r.P+r.U+r.V,"sf partition");assert(r.P===acc[0].P,"prime unaffected");
      assert(r.V-acc[0].V===r.F-acc[0].F+acc[0].U-r.U,"adaptive difference");maskChecks++;
      assert(r.A===r.E+r.S+r.R&&r.E===r.F2+r.Vall,"full partition");fullChecks++;
    }
    windows++;
  }
  const popParity=x=>{let s=0;while(x){s^=1;x&=x-1}return s};
  const sign=(i,j)=>popParity(i&j)?-1:1;
  let gramChecks=0,balancedRows=0,budgetChecks=0,energyChecks=0,defectChecks=0;
  for(const z of [101,257,1009,4099]){
    const lower=primes.filter(p=>2*p>=z&&p<=z),upper=primes.filter(p=>p>z&&p<=2*z);
    let K=1;while(2*K<=lower.length)K*=2;assert(K>=4&&upper.length>=K/4,"supply");
    const ps=lower.slice(0,K),added=upper.slice(0,K/4), prod=arr=>arr.reduce((v,p)=>v*BigInt(p),1n), addProd=prod(added);
    const R=BigInt(z)**4n/BigInt(K), simulatedRows=R*BigInt(K-1);
    const S0=Math.expm1(-primes.filter(p=>p>z).reduce((s,p)=>s+Math.log1p(-1/(p*p)),0));
    // tail beyond M: sum_{a>M} a^-2 <= 1/M; product upper bound from -log(1-u)<=2u.
    const Smax=Math.expm1(Math.log1p(S0)+2/M);
    const removedAdded=added.reduce((s,p)=>s+1/(p*p),0);
    let minRel=1,maxRel=0;
    const H=Array.from({length:K},(_,i)=>Int8Array.from({length:K},(_,j)=>sign(i,j)));
    for(let i=0;i<K;i++)for(let j=0;j<K;j++){
      let dot=0;for(let k=0;k<K;k++)dot+=H[i][k]*H[j][k];
      assert(dot===(i===j?K:0),"Hadamard Gram");gramChecks++;
    }
    for(let i=1;i<K;i++){
      const rem=ps.filter((p,j)=>H[i][j]===-1);assert(rem.length===K/2,"balanced");balancedRows++;
      assert(prod(rem)>=addProd,"budget");budgetChecks++;
      const u=rem.reduce((s,p)=>s+1/(p*p),0),v=removedAdded;
      const ratioLog=rem.reduce((s,p)=>s-Math.log1p(-1/(p*p)),0)+added.reduce((s,p)=>s+Math.log1p(-1/(p*p)),0);
      // (S0+1)*exp(ratioLog)-1-u, evaluated with no cancellation.
      const defect=-(1+Smax)*Math.expm1(ratioLog)+u;
      // ratioLog positive here because |removed|=2|added| and lower primes smaller.
      assert(ratioLog>=0,"ratio sign");assert(defect>=v/2&&defect>0,"strict defect in finite checks");defectChecks++;
      const rel=defect/Smax;minRel=Math.min(minRel,rel);maxRel=Math.max(maxRel,rel);
    }
    for(let s=0;s<10;s++){
      const c=ps.map((p,j)=>BigInt(((j+1)*(s+3)*17)%43-21));
      let e=0n;for(let i=1;i<K;i++){let q=0n;for(let j=0;j<K;j++)q+=BigInt(H[i][j])*c[j];e+=q*q}
      const A=c.reduce((a,x,j)=>a+x*x*BigInt(ps[j])**2n,0n);
      assert(R*e<=4n*BigInt(z)**2n*A,"aggregate norm");energyChecks++;
    }
    rows.push({z,K,balancedPatterns:K-1,multiplicity:R.toString(),abstractBadRows:simulatedRows.toString(),minRelativeDefectLowerEstimate:minRel,maxRelativeDefectLowerEstimate:maxRel});
  }
  return {windows,divisorChecks,oddChecks,partitionChecks,maskChecks,fullChecks,gramChecks,balancedRows,budgetChecks,energyChecks,defectChecks,rows};
}
console.log(JSON.stringify(run(),null,2));
