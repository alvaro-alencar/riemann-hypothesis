// Esmeralda 154. Run with node. Exact rational-product and weighted CS checks; numerical scale diagnostic only.
function run(){
  const ps=[3,5,7,11,13,17,19,23,29,31,37,41];
  const eq=(a,b)=>{if(a!==b)throw Error(`${a} != ${b}`)};
  let configurations=0,subsets=0,identities=0,cs=0;
  for(let k=1;k<=12;k++)for(let seed=0;seed<5;seed++){
    const p=ps.slice(0,k).map(BigInt), b=p.map((_,i)=>BigInt(1+((i+1)*(seed+3))%29)), h=p.map((_,i)=>BigInt((i*7+seed*3)%6));
    // v=2/3, t=3/2, synthetic sin^2=h/5. Omit the common probability denominator prod(p+2).
    let Z=0n,L=0n,F=0n, X=0n,Y=0n,C=0n;
    for(let mask=0;mask<2**k;mask++){
      let v=1n,f=1n,w=1n,len=2n,n=0n;
      for(let i=0;i<k;i++){
        if(mask&(1<<i)){v*=4n;f*=6n*h[i];w*=2n;len+=b[i];n++}
        else{v*=3n*p[i];f*=10n*p[i];w*=p[i]}
      }
      Z+=v;L+=v*len;F+=f;
      // Exact weighted Cauchy-Schwarz for arbitrary nonnegative test values:
      // X=sum(w v^N len^2), Y=sum(w t^N val^2), C=sum(w len val).
      let val=1n+(BigInt(mask+seed)%31n);
      X+=w*2n**n*3n**(BigInt(k)-n)*len*len;
      Y+=w*3n**n*2n**(BigInt(k)-n)*val*val;
      C+=w*len*val;
      subsets++;
    }
    const prod=p.reduce((a,x)=>a*(3n*x+4n),1n);
    eq(Z,prod);
    let expected=2n*prod;
    for(let i=0;i<k;i++)expected+=4n*b[i]*(prod/(3n*p[i]+4n));
    eq(L,expected);
    eq(F,p.reduce((a,x,i)=>a*(10n*x+6n*h[i]),1n));
    if(C*C*6n**BigInt(k)>X*Y)throw Error("CS");
    identities+=3;cs++;configurations++;
  }
  // Check the dyadic summation of the two competing scale weights numerically.
  const eta=1/12;
  const diagnostics=[];
  for(const ell of [16,64,256,1024]){
    const logV=ell-2*Math.log(ell), lo=Math.log(ell), hi=logV-Math.log(ell);
    const bound=4/eta*Math.exp(-eta*lo/4)+Math.exp(-eta*Math.log(ell))/eta;
    let integral=0;
    if(hi>lo)for(let i=0;i<20000;i++){
      const s=lo+(hi-lo)*(i+.5)/20000;
      integral+=Math.exp(-eta*Math.min(s/4,logV-s))*(hi-lo)/20000;
    }
    if(integral>bound+1e-8)throw Error("integral");
    diagnostics.push([ell,Number(integral.toFixed(6)),Number(bound.toFixed(6))]);
  }
  return {configurations,subsets,identities,cs,diagnostics};
}
console.log(JSON.stringify(run()));
