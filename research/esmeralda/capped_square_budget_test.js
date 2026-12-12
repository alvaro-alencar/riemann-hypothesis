"use strict";
function run(){
  const ps=[2,3,5,7,11,13,17,19,23,29], m=ps.length;
  const G=ps.reduce((a,p)=>a*BigInt(p)**2n,1n);
  const top=241**2, prime=new Uint8Array(top+1); prime.fill(1,2);
  for(let p=2;p*p<=top;p++)if(prime[p])for(let t=p*p;t<=top;t+=p)prime[t]=0;
  let cases=0,localChecks=0,subsetChecks=0,optimalChecks=0,physicalWindows=0;
  const abs=x=>x<0n?-x:x;
  const check=(v,D)=>{
    for(let k0=1;k0<=4;k0++){
      const w=ps.map(p=>G*D/BigInt(p)**2n), cap=w.map(x=>x<w[k0-1]?x:w[k0-1]);
      // v[i] is p_i^2 times P_i/H, scaled by D.
      const phys=v.map((x,i)=>G/BigInt(ps[i])**2n*x);
      const err=v.map((x,i)=>cap[i]*abs(x-D)/D);
      // D divides cap[i], so the multiplication/division is exact.
      for(let i=0;i<m;i++){if(cap[i]%D!==0n||phys[i]<cap[i]-err[i])throw Error("local");localChecks++;}
      const E=err.reduce((a,b)=>a+b,0n);
      for(let k=k0;k<=5;k++){
        const tail=w.slice(k).reduce((a,b)=>a+b,0n);
        let min=null, minCap=null;
        for(let mask=0;mask<1<<m;mask++){
          let used=0,actual=0n,b=0n;
          for(let i=0;i<m;i++)if(mask>>i&1)used++;else {actual+=phys[i];b+=cap[i];}
          if(used>k)continue;
          if(actual<tail-E||b<tail)throw Error("uniform subset");
          if(min===null||actual<min)min=actual;
          if(minCap===null||b<minCap)minCap=b;
          subsetChecks++;
        }
        if(minCap!==tail||min<tail-E)throw Error("optimal");
        optimalChecks++;
      }
      cases++;
    }
  };
  for(let n=40;n<=240;n+=5){
    const X=n*n,H=2*n+1,B=X+H,D=BigInt(H)**5n;
    const v=ps.map(a=>{
      let s=0n;
      for(let p=Math.floor(X/(a*a))+1;p*a*a<B;p++)if(prime[p]){
        const t=a*a*p;
        s+=30n*BigInt(t-X)**2n*BigInt(B-t)**2n*BigInt(p%13+1);
      }
      return BigInt(a)**2n*s;
    });
    check(v,D);physicalWindows++;
  }
  for(let seed=0;seed<40;seed++)check(ps.map((p,i)=>BigInt((seed*31+i*17+seed*i*7)%29)),10n);
  return {cases,localChecks,subsetChecks,optimalChecks,physicalWindows,syntheticVectors:40};
}
console.log(JSON.stringify(run()));
