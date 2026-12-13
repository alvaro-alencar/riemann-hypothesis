function run(){
  const assert=(b,m)=>{if(!b)throw Error(m)};
  function choose(n,k){if(k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x)}
  function up(r,k){let s=0;for(let i=0;i<=Math.min(r,k);i++)s+=(i%2?-1:1)*choose(r,i);return s}
  function weights(r,k){
    let p=r.map((v,i)=>up(v,k[i])), a=p.reduce((x,y)=>x*y,1), exact=r.every(v=>!v)?1:0;
    let b=r.reduce((x,v,i)=>x+choose(v,k[i])*p.reduce((z,w,j)=>z*(j===i?1:w),1),0);
    return [a,b,exact];
  }
  const primes=[2,3,5,7,11,13,17,19,23,29,31,37], groups=[primes.slice(0,4),primes.slice(4,7),primes.slice(7)];
  let masks=0, density=0, support=0, witnesses=0, windows=0;
  for(const k of [[2,2,2],[2,4,6],[4,2,4],[4,4,4]]){
    let sumA=0n,sumB=0n,sumI=0n,den=1n;
    for(const p of primes)den*=BigInt(p*p);
    for(let mask=0;mask<1<<primes.length;mask++){
      let r=[0,0,0], w=1n;
      for(let i=0;i<primes.length;i++){
        let hit=(mask>>i)&1,p=primes[i];
        r[i<4?0:i<7?1:2]+=hit;
        w*=BigInt(hit?2*p-1:(p-1)*(p-1));
      }
      let [a,b,exact]=weights(r,k);
      assert(0<=a-exact&&a-exact<=b,"pointwise");
      sumA+=w*BigInt(a);sumB+=w*BigInt(b);sumI+=w*BigInt(exact);masks++;
    }
    const factors=groups.map((ps,j)=>{
      let u=0n,err=0n,v=0n;
      for(let m=0;m<1<<ps.length;m++){
        let r=0,w=1n;
        for(let i=0;i<ps.length;i++){let h=(m>>i)&1,p=ps[i];r+=h;w*=BigInt(h?2*p-1:(p-1)*(p-1))}
        u+=w*BigInt(up(r,k[j]));err+=w*BigInt(choose(r,k[j]));if(!r)v+=w;
      }
      assert(u>=v&&u-v<=err,"local density");return [u,err,v];
    });
    assert(sumA===factors.reduce((x,f)=>x*f[0],1n),"product main");
    assert(sumI===factors.reduce((x,f)=>x*f[2],1n),"product exact");
    assert(sumB===factors.reduce((x,f,i)=>x+f[1]*factors.reduce((z,g,j)=>z*(j===i?1n:g[0]),1n),0n),"product error");
    assert(sumA-sumI<=sumB&&sumI<=den,"expectation");density+=4;
  }
  const eta=1e-4;
  for(let i=1;i<=40;i++)for(let j=1;j<=100;j++){
    let c=eta/(8*i), logN=1000*j/c, logq=c*logN;
    let k0=2*Math.floor(eta*logN/(8*logq)), s=0;
    for(let a=0;logq/2**a>=Math.log(2);a++)s+=(k0+2*a)*logq/2**a;
    assert(s<=eta*logN*(1+1e-12),"support budget");support++;
  }
  function lambda(n){let s=1;for(let p=2;p*p<=n;p++)while(n%p===0){s=-s;n/=p}return n>1?-s:s}
  for(let n=10;n<=90;n++)for(const p of [2,3,5])for(const q of [7,11]){
    let d=p*q, sum=0n, approx=0n, err=0n;
    let g=[primes.filter(r=>r<=q&&r>3),primes.filter(r=>r<=3)], k=[2,2];
    for(let t=n*n+1;t<(n+1)**2;t++){
      if(t%d)continue;
      let m=t/d, x=BigInt(t-n*n), y=BigInt((n+1)**2-t), w=x*x*y*y;
      for(let u=1;u<=m;u++){if(m%u)continue;let v=m/u;if(u>d*v||v>d*u)continue;
        let r=g.map(ps=>ps.filter(l=>m%l===0).length);
        let [a,b,e]=weights(r,k), sign=BigInt(lambda(v));
        sum+=sign*w*BigInt(e);approx+=sign*w*BigInt(a);err+=w*BigInt(b);witnesses++;
      }
    }
    let gap=approx-sum;assert((gap<0n?-gap:gap)<=err,"signed window");windows++;
  }
  return {masks,density,support,witnesses,windows};
}
console.log(JSON.stringify(run(), null, 2));
