'use strict';
function run(){
  const abs=x=>x<0n?-x:x;
  const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
  const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<=0n)throw Error("denominator");const g=gcd(n,d);return [n/g,d/g]};
  const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
  const neg=x=>[-x[0],x[1]], sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]);
  const cmp=(x,y)=>x[0]*y[1]-x[1]*y[0], eq=(x,y)=>cmp(x,y)===0n;
  const assert=(x,s)=>{if(!x)throw Error(s)};
  const approx=x=>Number(x[0]*10n**18n/x[1])/1e18;
  function norm(a,b,cs){
    let signs=[[0,1]];
    for(const c of cs)signs=signs.flatMap(([x,s])=>[[x+c,s],[x-c,-s]]);
    let events=signs.flatMap(([x,s])=>[[x-a-b,s],[x+a-b,-s],[x+b-a,-s],[x+a+b,s]]).sort((p,q)=>p[0]-q[0]);
    let x=BigInt(events[0][0]),s=0n,y=0n,I=Q(0);
    for(const [v,w] of events){
      const d=BigInt(v)-x,z=y+s*d;
      I=add(I,y*z>=0n?Q(d*(abs(y)+abs(z)),2n):Q(d*(y*y+z*z),2n*(abs(y)+abs(z))));
      x=BigInt(v);y=z;s+=BigInt(w);
    }
    assert(y===0n&&s===0n,"exterior");
    return mul(I,Q(1n,4n*BigInt(a*b)*2n**BigInt(cs.length)));
  }
  let cases=0,strict=0,ties=0;
  for(let b=1;b<=12;b++)for(let a=1;a<=b;a++)for(let c=b;c<=3*b;c++)for(let e=c;e<=3*b;e++){
    const h=Math.max(0,a+b-c),j=Math.max(0,a+b+c-2*e);
    const expect=sub(sub(Q(1),Q(h*h,4*a*b)),Q(j*j,12*a*b));
    assert(eq(norm(a,b,[c,e]),expect),"four-anchor exact geometry");
    if(j>0)strict++;
    if(a+b+c===2*e)ties++;
    cases++;
  }
  // Exact rational quadrature: lower Taylor sum for F(s), lower geometric sum for 1/(1+s).
  const N=24;
  function moment(p,l){
    let out=Q(0),bin=1n;
    for(let i=0;i<=l;i++){
      out=add(out,Q((i%2?-1n:1n)*bin,BigInt(p+i+1)**2n));
      if(i<l)bin=bin*BigInt(l-i)/BigInt(i+1);
    }
    assert(cmp(out,Q(0))>0n,"positive beta derivative");
    return out;
  }
  let low=Q(0);
  for(let j=0;j<N;j++)for(let l=0;l<N;l++){
    low=add(low,mul(Q(j%2?-1:1,3n*2n**BigInt(j+l+2)*BigInt(j+3)),moment(j+3,l)));
  }
  const error=add(Q(1n,3n*2n**BigInt(N+1)*BigInt(N+3)*BigInt(N+4)**2n),Q(1n,288n*2n**BigInt(N)));
  const high=add(low,error);
  function atanBounds(d){
    let s=Q(0);
    for(let j=0;j<12;j++)s=add(s,Q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1)));
    return [s,add(s,Q(1n,25n*BigInt(d)**25n))];
  }
  const A=atanBounds(5),B=atanBounds(239);
  const piLo=sub(mul(Q(16),A[0]),mul(Q(4),B[1])),piHi=sub(mul(Q(16),A[1]),mul(Q(4),B[0]));
  const m2lo=sub(sub(Q(11,8),mul(Q(1,24),mul(piHi,piHi))),high);
  const m2hi=sub(sub(Q(11,8),mul(Q(1,24),mul(piLo,piLo))),low);
  assert(cmp(m2lo,Q(962012687,1000000000))>0n&&cmp(m2hi,Q(962012689,1000000000))<0n,"rational enclosure");
  // For K>=17 the explicit tail is bounded by (121/8)(K+1)(33/35)^K.
  // Also use the fixed w=21/20 bound.
  function tail(K){
    const k=BigInt(K);
    const x=Q(550n*20n**k,21n**k);
    if(K<17)return x;
    const y=Q(121n*(k+1n)*33n**k,8n*35n**k);
    return cmp(x,y)<0n?x:y;
  }
  const thresholds=[100,1000,10000].map(d=>{
    let k=1;while(cmp(tail(k),Q(1,d))>=0n)k++;
    return {target:1/d,K:k,bound:approx(tail(k))};
  });
  return {cases,strict,ties,quadratureTerms:N*N,correction:[approx(low),approx(high)],m2:[approx(m2lo),approx(m2hi)],thresholds};
}
console.log(JSON.stringify(run(),null,2));
