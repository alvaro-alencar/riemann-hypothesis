'use strict';
function run(){
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){while(b){[a,b]=[b,a%b]}return abs(a)}
  function corners(a,b,cs){
    let pairs=[[0,1]];
    for(const c of cs)pairs=pairs.flatMap(([x,s])=>[[x+c,s],[x-c,-s]]);
    return pairs.flatMap(([x,s])=>[ [x-a-b,s],[x+a-b,-s],[x+b-a,-s],[x+a+b,s] ]).sort((u,v)=>u[0]-v[0]);
  }
  function rho(a,b,cs){
    const es=corners(a,b,cs);let x=es[0][0],s=0,y=0,area=0;
    for(const [v,w] of es){const d=v-x,z=y+s*d;area+=d*(y*z>=0?(Math.abs(y)+Math.abs(z))/2:(y*y+z*z)/(2*(Math.abs(y)+Math.abs(z))));x=v;y=z;s+=w}
    const r=area/(4*a*b*2**cs.length);
    if(!Number.isFinite(r)||r<0||r>1+1e-5)throw Error("invalid norm "+r);
    return r;
  }
  function exact(a,b,cs){
    const es=corners(a,b,cs);let x=BigInt(es[0][0]),s=0n,y=0n,N=0n,D=1n;
    for(const [v,w] of es){const d=BigInt(v)-x,z=y+s*d;let p,q;
      if(y*z>=0n){p=d*(abs(y)+abs(z));q=1n}else{p=d*(y*y+z*z);q=abs(y)+abs(z)}
      N=N*q+p*D;D*=q;const g=gcd(N,D);N/=g;D/=g;x=BigInt(v);y=z;s+=BigInt(w)}
    if(y!==0n||s!==0n)throw Error("nonzero exterior");
    D*=8n*BigInt(a*b)*2n**BigInt(cs.length);
    if(N>D||N<0n)throw Error("exact contraction");
    return [N,D];
  }
  let checks=0,one=0,maxError=0;
  for(let b=1;b<=9;b++)for(let a=1;a<=b;a++)for(let c=b;c<=3*b;c++)for(const cs of [[c],[c,c+b],[c,c+b,c+2*b]]){
    const [N,D]=exact(a,b,cs),r=rho(a,b,cs),e=Math.abs(r-Number(N)/Number(D));maxError=Math.max(maxError,e);if(e>1e-12)throw Error("area mismatch");
    if(cs.length===1){let h=BigInt(Math.max(0,a+b-c));if(N*BigInt(4*a*b)!==D*(BigInt(4*a*b)-h*h))throw Error("three-anchor identity");one++}
    checks++;
  }
  function random(seed){return ()=>{seed=(seed+0x6D2B79F5)|0;let t=seed;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return (((t^(t>>>14))>>>0)+0.5)/4294967296}}
  const samples=4096,results=[];
  for(const seed of [15801,15802]){
    const rand=random(seed),means=[];let monotonic=0;
    for(let k=0;k<=9;k++){
      let sum=0;
      for(let i=0;i<samples;i++){
        const a=rand();let c=1;const cs=[];
        for(let j=0;j<k;j++){c/=Math.sqrt(rand());cs.push(c)}
        const r=rho(a,1,cs);sum+=r;
        if(k&&i<100){const prev=rho(a,1,cs.slice(0,-1));if(r>prev+1e-6)throw Error("contraction mismatch");monotonic++}
      }
      means.push(sum/samples);
    }
    const factor=Math.exp(-2*0.5772156649015329);
    results.push({seed,means:means.map(x=>+x.toFixed(8)),partial7:factor*means.slice(0,8).reduce((a,b)=>a+b,0),partial9:factor*means.reduce((a,b)=>a+b,0),monotonic});
  }
  return {checks,one,maxError,samples,exactMean1:11/8-Math.PI**2/24,results};
}
console.log(JSON.stringify(run(),null,2));
