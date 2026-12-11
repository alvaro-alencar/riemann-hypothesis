function run(){
 const assert=(b,s)=>{if(!b)throw Error(s)};
 const N=2048,limit=(N+1)**2,spf=new Int32Array(limit);
 for(let i=2;i<limit;i++)if(spf[i]===0){spf[i]=i;if(i*i<limit)for(let j=i*i;j<limit;j+=i)if(spf[j]===0)spf[j]=i;}
 const fact=t=>{const a=[];while(t>1){const p=spf[t];a.push(p);t/=p;}return a;};
 const divs=a=>{let ds=[1];for(const p of a)ds=ds.concat(ds.map(d=>d*p));return ds;};
 const mn=(a,b)=>a<b?a:b;
 let checks=0, examples=[],stats={};
 for(const s of [0,0.05,0.15]){
  const row={windows:0,eligibleTriples:0,greedyPositive:0,upperAllowsAll:0,greedyAllowsAll:0,exactSingleWindows:0,exactSinglePrimes:0,totalC:0,totalGreedy:0,totalUpper:0,maxGreedyRatio:0};
  for(let n=128;n<=N;n+=8){
   const X=n*n,H=2*n+1,B=(n+1)**2,D=Math.floor(n**(1+s)),z=n**.05;
   const w=t=>30n*BigInt(t-X)**2n*BigInt(B-t)**2n;
   const primes=[],triples=[],semis=new Map();
   for(let t=X+1;t<B;t++){
    const f=fact(t);
    if(f.length===1&&t>D){primes.push({t,w:w(t)});continue;}
    if(f[0]<=z||new Set(f).size!==f.length)continue;
    if(f.length===2&&f[0]<=n&&f[1]>D){
     const p=f[0],a={t,w:w(t),f};if(!semis.has(p))semis.set(p,[]);semis.get(p).push(a);
    }
    if(f.length===3&&f[2]<=n&&f[0]*f[1]>D)triples.push({t,w:w(t),f});
   }
   const good=triples.filter(a=>a.f.every(p=>semis.has(p)));
   const C=primes.reduce((s,p)=>s+p.w,0n);if(C===0n)continue;
   const cap=new Map([...semis].map(([p,a])=>[p,a.reduce((s,x)=>s+2n*x.w,0n)])); // units doubled
   const vertices=new Set(good.flatMap(a=>a.f));
   const U=mn(2n*good.reduce((s,a)=>s+2n*a.w,0n),2n*[...vertices].reduce((s,p)=>s+cap.get(p),0n)/3n); // doubled removable mass
   let rem=new Map(cap),sum=0n;
   const sorted=good.slice().sort((a,b)=>a.w>b.w?-1:a.w<b.w?1:0);
   for(const a of sorted){let v=mn(2n*a.w,C-sum);for(const p of a.f)v=mn(v,rem.get(p));for(const p of a.f)rem.set(p,rem.get(p)-v);sum+=v;if(sum===C)break;}
   assert(2n*sum<=U,"greedy upper");checks++;
   row.windows++;row.eligibleTriples+=good.length;row.greedyPositive+=Number(sum>0n);row.upperAllowsAll+=Number(U>=2n*C);row.greedyAllowsAll+=Number(sum===C);
   const gr=Number(sum)/Number(C),ur=Math.min(1,Number(U)/Number(2n*C));
   row.totalC+=Number(C)/H**4;row.totalGreedy+=Number(sum)/H**4;row.totalUpper+=ur*Number(C)/H**4;row.maxGreedyRatio=Math.max(row.maxGreedyRatio,gr);
   const best=new Map([...semis].map(([p,a])=>[p,a.reduce((x,y)=>x.w>=y.w?x:y)]));
   const candidates=good.map(a=>({...a,capacity:a.f.reduce((v,p)=>mn(v,2n*best.get(p).w),2n*a.w)}));
   let found=false;
   for(const pr of primes){
    const lo=candidates.find(a=>a.t<pr.t&&a.capacity>=pr.w),hi=candidates.find(a=>a.t>pr.t&&a.capacity>=pr.w);
    if(!lo||!hi)continue;
    row.exactSinglePrimes++;found=true;
    // Endpoint perturbation in doubled units: prime -2w, triple -w, 3 semis +w.
    for(const a of [lo,hi]){
     const changes=[{t:pr.t,f:[pr.t],w:pr.w,x:-2n*pr.w},{...a,x:-pr.w},...a.f.map(p=>({...best.get(p),x:pr.w}))];
     const marg=new Map();
     let A0=0n,logCoeffs=new Map();
     for(const o of changes){
      assert(o.x>=-2n*o.w&&o.x<=2n*o.w,"bounded weights");checks++;
      assert(o.f.every(p=>p>z)&&new Set(o.f).size===o.f.length,"rough squarefree");checks++;
      for(const d of divs(o.f))if(d<=D)marg.set(d,(marg.get(d)||0n)+o.x);
      A0+=o.x*BigInt(o.f.length===1?1:o.f.length===2?0:-2);
      if(o.f.length===1)logCoeffs.set(o.t,(logCoeffs.get(o.t)||0n)+o.x);
      if(o.f.length===2)logCoeffs.set(o.f[0],(logCoeffs.get(o.f[0])||0n)+2n*o.x);
     }
     assert([...marg.values()].every(x=>x===0n)&&A0===0n,"all divisors and A0");checks++;
     assert(logCoeffs.get(pr.t)===-2n*pr.w&&a.f.every(p=>logCoeffs.get(p)===2n*pr.w)&&logCoeffs.size===4,"symbolic log coefficients");checks++;
    }
    assert(lo.t<pr.t&&pr.t<hi.t,"strict log bracketing");checks++;
    if(examples.filter(x=>x.s===s).length<2){
     const theta=Math.log(hi.t/pr.t)/Math.log(hi.t/lo.t);
     examples.push({s,n,D,prime:pr.t,weight:pr.w.toString(),lo:{t:lo.t,f:lo.f,semis:lo.f.map(p=>best.get(p).t)},hi:{t:hi.t,f:hi.f,semis:hi.f.map(p=>best.get(p).t)},theta});
    }
   }
   row.exactSingleWindows+=Number(found);
  }
  stats[s]=row;
 }
 return {checks,stats,examples};
}
console.log(JSON.stringify(run(),null,2));
