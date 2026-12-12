"use strict";
function run(){
  const fail=(x,s)=>{if(!x)throw Error(s)};
  const pop=x=>{let s=0;while(x){x&=x-1;s++}return s};
  const bin=(n,k)=>{let b=1;for(let i=1;i<=k;i++)b=b*(n-i+1)/i;return Math.round(b)};
  const cf=w=>{let L=w.reduce((a,b)=>a+b,0),v=0;for(let s=0;s<(1<<w.length);s++){let d=0;for(let i=0;i<w.length;i++)if(s>>i&1)d+=w[i];v+=(pop(s)%2?-1:1)*Math.max(0,L-2*d)}return v};
  const stats={syntheticVectors:0,disjointPairs:0,coefficientChecks:0,physicalWindows:0,integers:0,physicalMultiplicity:0,realLogChecks:0,aggregateChecks:0,sieveLevels:0,sievePointChecks:0};
  for(let m=2;m<=8;m++)for(let q=0;q<30;q++){
    let w=Array.from({length:2*m},(_,i)=>1+((q+3)*(i+5)*17+i*i*13)%31).sort((a,b)=>a-b), L=w.reduce((a,b)=>a+b,0);
    let D=[];
    for(let s=0;s<1<<(2*m-1);s++)if(pop(s)===m-2){let a=w[0];for(let i=0;i<2*m-1;i++)if(s>>i&1)a+=w[i+1];D.push([s,a])}
    fail(D.length===bin(2*m-1,m-2),"subset count");
    fail(2*D.filter(x=>2*x[1]<=L-2*w[0]).length>=D.length,"synthetic half");
    if(m<=5)for(let a of D)for(let b of D)if(!(a[0]&b[0])){fail(a[1]+b[1]<=L-2*w[0],"disjoint pair");stats.disjointPairs++}
    fail(Math.abs(cf(w))<=2*bin(2*m-2,m-1)*w[0],"coefficient bound");stats.coefficientChecks++;stats.syntheticVectors++;
    fail(bin(2*m-2,m-1)<=2*bin(2*m-1,m-2),"binomial ratio");
  }
  function factor(t){let f=[];for(let p=2;p*p<=t;p+=(p===2?1:2))if(t%p===0){let e=0;do{t/=p;e++}while(t%p===0);f.push([p,e])}if(t>1)f.push([t,1]);return f}
  const zs=[2,3,5,7,11],Ms=[2,3,4,5],ns=[];
  for(let n=40;n<=600;n+=11)ns.push(n);
  ns.push(900,1200,2000,3100,3114,3120,3300);
  for(let n of ns){
    const X=n*n,H=2*n+1,B=X+H, lhs=zs.map(()=>Ms.map(()=>0n)),rhs=zs.map(()=>Ms.map(()=>0n));
    for(let t=X+1;t<B;t++){
      stats.integers++;
      let f=factor(t),p=f[0][0],r=f.length;
      if(p<=zs[0]||f[0][1]!==1||r<2)continue;
      let w=f.map(x=>Math.floor(Math.log2(x[0]))+1),W=30n*BigInt(t-X)**2n*BigInt(B-t)**2n;
      let cnt=Array(r+1).fill(0);
      for(let s=1;s<1<<r;s+=2){let d=1;for(let i=0;i<r;i++)if(s>>i&1)d*=f[i][0];if(d*p<=n+1)cnt[pop(s)]++}
      let sf=f.every(x=>x[1]===1),m=r/2,A=0;
      if(sf&&r%2===0&&m>=2){
        fail(2*cnt[m-1]>=bin(r-1,m-2),"physical half");
        A=Math.abs(cf(w));
        fail(A<=2*bin(r-2,m-1)*w[0],"physical coefficient");
        fail(A<=8*w[0]*cnt[m-1],"physical incidence");
        stats.physicalMultiplicity++;stats.coefficientChecks++;
        let al=Math.abs(cf(f.map(x=>Math.log(x[0]))));
        fail(al<=2*bin(r-2,m-1)*Math.log(p)+1e-8,"real log bound");stats.realLogChecks++;
      }
      for(let i=0;i<zs.length;i++)if(p>zs[i])for(let j=0;j<Ms.length;j++){
        if(sf&&r%2===0&&m>=Ms[j])lhs[i][j]+=W*BigInt(A);
        let c=cnt.slice(Ms[j]-1).reduce((a,b)=>a+b,0);
        rhs[i][j]+=W*BigInt(8*w[0]*c);
      }
    }
    for(let i=0;i<zs.length;i++)for(let j=0;j<Ms.length;j++){fail(lhs[i][j]<=rhs[i][j],"aggregate incidence");stats.aggregateChecks++}
    stats.physicalWindows++;
  }
  function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
  for(let D=1;D<=36;D++){
    const mu=[0],phi=[0];let den=1n;
    for(let d=1;d<=D;d++){let f=factor(d);mu[d]=f.some(x=>x[1]>1)?0:(f.length%2?-1:1);phi[d]=f.reduce((a,x)=>a/x[0]*(x[0]-1),d);let v=BigInt(phi[d]);den=den/gcd(den,v)*v}
    const y=mu.map((v,d)=>d?BigInt(v)*den/BigInt(phi[d]):0n);
    let G=0n;for(let d=1;d<=D;d++)G+=BigInt(mu[d])*y[d];
    const lam=[0n];for(let d=1;d<=D;d++){let x=0n;for(let k=1;d*k<=D;k++)x+=BigInt(mu[k])*y[d*k];lam[d]=BigInt(d)*x;fail(-G<=lam[d]&&lam[d]<=G,"Selberg weight")}
    fail(lam[1]===G,"lambda one");
    let diag=0n;for(let r=1;r<=D;r++){let v=0n;for(let d=r;d<=D;d+=r)v+=lam[d]/BigInt(d);fail(v===y[r],"diagonal inversion");diag+=BigInt(phi[r])*v*v}
    fail(diag===den*G,"diagonal value");
    for(let v=1;v<=400;v++){let s=0n;for(let d=1;d<=D;d++)if(v%d===0)s+=lam[d];let f=factor(v);if(v===1||f[0][0]>D)fail(s===G,"rough weight");stats.sievePointChecks++}
    stats.sieveLevels++;
  }
  return stats;
}
console.log(JSON.stringify(run()));
