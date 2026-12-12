"use strict";
function run(){
  const pos=x=>Math.max(0,x);
  const check=(ok,msg)=>{if(!ok)throw new Error(msg)};
  const out={integerVectors:0,negativeVectors:0,sharpVectors:0,physicalWindows:0,windowIntegers:0,physicalSextuples:0,negativePhysical:0,exactDivisorTerms:0,goodPairChecks:0};
  function vector(w){
    const [a,b,c,d,e,f]=w,T=w.reduce((s,x)=>s+x,0),x=c+d+e-f;
    let A=0;
    for(let mask=0;mask<64;mask++){let s=0,k=0;for(let i=0;i<6;i++)if(mask&(1<<i)){s+=w[i];k++}A+=(k%2?-1:1)*pos(T-2*s)}
    const tau=y=>pos(Math.min(2*a,a+b-Math.abs(y)));
    const B=2*(tau(x-2*c)+tau(x-2*d)+tau(x-2*e)-tau(x));
    check(A===B,"tent identity "+w);
    check(pos(-A)<=Math.min(4*a,pos(8*T-60*a)),"negative bound "+w);
    if(A<0){check(f>d+e&&2*T>15*a,"necessary condition "+w);out.negativeVectors++}
    out.integerVectors++;
    return A;
  }
  function rec(w,start){if(w.length===6){vector(w);return}for(let j=start;j<=18;j++)rec([...w,j],j)}
  rec([],1);
  for(let a=2;a<=100;a+=2)for(let h=0;h<=a/2;h++){let w=[a,a,a,a,a,5*a/2+h];check(vector(w)===-8*h,"sharpness");out.sharpVectors++}
  function physical(primes){
    const p=primes.map(BigInt),t=p.reduce((s,x)=>s*x,1n);let num=1n,den=1n;
    for(let mask=0;mask<64;mask++){
      let d=1n,k=0;for(let i=0;i<6;i++)if(mask&(1<<i)){d*=p[i];k++}
      if(d*d<t){if(k%2){num*=d*d;den*=t}else{num*=t;den*=d*d}out.exactDivisorTerms++}
    }
    if(num<den){
      out.negativePhysical++;
      check(p[5]>p[3]*p[4]&&t*t>p[0]**15n,"physical sign");
      check(den<=num*p[0]**4n&&den*p[0]**60n<=num*t**8n,"physical coefficient");
    }
    for(let j=1;j<=4;j++){let d=p[0]*p[j];check((d*p[0])**2n<=t,"good divisor");out.goodPairChecks++}
    out.physicalSextuples++;
  }
  function factor(t){let m=t,p=[];for(let q=2;q*q<=m;q+=(q===2?1:2))if(m%q===0){m/=q;if(m%q===0)return null;p.push(q)}if(m>1)p.push(m);return p}
  for(let n=200;n<=1800;n+=40){out.physicalWindows++;for(let t=n*n+1;t<(n+1)*(n+1);t++){out.windowIntegers++;const p=factor(t);if(p&&p.length===6)physical(p)}}
  const pool=[];for(let i=2;i<=200;i++){const p=factor(i);if(p&&p.length===1)pool.push(i)}
  let seed=17;for(let j=0;j<2500;j++){let s=new Set();while(s.size<6){seed=(Math.imul(seed,1664525)+1013904223)>>>0;s.add(pool[seed%pool.length])}physical([...s].sort((a,b)=>a-b))}
  // A negative configuration from actual primes, with five similar small factors.
  for(const f of [100003,100019,100043,100049,100057]){const q=factor(f);check(q&&q.length===1,"prime");physical([101,103,107,109,113,f])}
  return out;
}
console.log(JSON.stringify(run()));
