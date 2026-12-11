function run(){
  const check=(x,s)=>{if(!x)throw Error(s)};
  const pos=x=>Math.max(0,x),sum=a=>a.reduce((s,x)=>s+x,0);
  function alt(a,fn){let v=0;for(let j=0;j<2**a.length;j++){let t=0,k=0;for(let i=0;i<a.length;i++)if((j>>i)&1){t+=a[i];k++}v+=(k%2?-1:1)*fn(t)}return v}
  const A=a=>alt(a,s=>pos(sum(a)-2*s));
  let vectors=0,signCases=0,dominant=0,sharp=0,twoLarge=0;
  function enumerate(a,r,lo,max){if(a.length===r){const b=a.slice(0,-1),p=a.at(-1),delta=sum(b)-p,v=A(a);
    check(v===-2*alt(b,s=>pos(delta-2*s)),"largest complement");
    if(delta<=0){check(v===0,"dominant");dominant++}
    if(delta*(r-2)<=2*(r-1)*a[0]){check(v<=0,"sign threshold");signCases++}
    const rest=a.slice(0,-2),q=a.at(-2),gap=p-q;
    if(p+q>=sum(rest)){check(v===-alt(rest,s=>pos(Math.abs(sum(rest)-2*s)-gap)),"two large formula");twoLarge++}
    vectors++;return;}
    for(let j=lo;j<=max;j++)enumerate([...a,j],r,j,max)
  }
  for(const r of [4,6,8,10])enumerate([],r,1,6);
  for(const r of [6,8,10,12]){
    const a=r-2,critical=2*(r-1);
    for(const h of [-1,0,1]){
      const delta=critical+h,b=(r-1)*a-delta,w=Array(r-1).fill(a).concat(b);
      check(b>=a,"ordered sharp family");const v=A(w);
      check(v===2*((r-2)*delta-2*(r-1)*a),"sharp expression");
      check(Math.sign(v)===Math.sign(h),"threshold sharp");sharp++;
    }
  }
  const primes=[2,3,5,7,11,13,17,19,23];
  let inclusion=0,pairChecks=0,budget=0;
  for(const e of [1,2,6,30,210])for(let a=1;a<=30;a++)for(let b=1;b<=30;b++){
    const ps=primes.filter(p=>e%p===0);
    const prod=ps.reduce((v,p)=>v*((a%p===0?1:0)+(b%p===0?1:0)-(a%p===0&&b%p===0?1:0)),1);
    check(prod===(a*b%e===0?1:0),"pair inclusion");inclusion++;
  }
  for(const n of [64,128,256,512])for(const m of [1,2,3,6])for(const q1 of [1,2,3])for(const q2 of [1,2,5]){
    const lo=Math.floor(85*n/100)+1,hi=Math.floor(Math.sqrt((n+1)**2/m));
    let exact=0,direct=0;for(let a=lo;a<=hi;a++)if(a%q1===0){
      exact+=Math.floor(((n+1)**2-1)/(m*a*q2))-Math.floor(n*n/(m*a*q2));
      for(let b=Math.floor(n*n/(m*a))+1;b*m*a<(n+1)**2;b++)if(b%q2===0)direct++;
    }
    check(exact===direct,"floor count");pairChecks++;
  }
  for(let d=1;d<=100;d++){
    // delta=d/10000, all exponents scaled by 10000.
    check(6250+d<7500&&5500+3*d<7500,"second derivative budget");
    check(8500+3*d<10000,"cofactor total");budget++;
  }
  let layerCases=0;
  for(let k=1;k<=8;k++){
    let direct=0n;
    const D=primes.reduce((a,p)=>a*BigInt(p),1n);
    for(let mask=1;mask<2**primes.length;mask++){
      const idx=primes.filter((_,i)=>(mask>>i)&1);
      if(idx.length!==k)continue;
      direct+=BigInt(idx[0])*idx.reduce((a,p)=>a*(D/BigInt(p)),1n);
    }
    let layered=0n;
    for(let u=1;u<=23;u++){
      const dp=Array(k+1).fill(0n);dp[0]=1n;
      for(const p of primes.filter(p=>p>=u))for(let j=k;j>=1;j--)dp[j]+=dp[j-1]*(D/BigInt(p));
      layered+=dp[k];
    }
    check(direct===layered,"min layer identity");layerCases++;
  }
  return {vectors,signCases,dominant,sharp,twoLarge,inclusion,pairChecks,budget,layerCases};
}
console.log(JSON.stringify(run(), null, 2));
