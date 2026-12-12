function run(){
  const check=(x,msg)=>{if(!x)throw Error(msg)};
  const choose=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return Math.round(r)};
  function subsets(n,k){const a=[];for(let mask=0;mask<(1<<n);mask++){let count=0;for(let j=0;j<n;j++)count+=(mask>>j)&1;if(count===k)a.push(mask)}return a}
  let seed=9142;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
  const out={synthetic:0,badPairs:0,coefficientChecks:0,physicalWindows:0,physicalIntegers:0,physicalWitnesses:0,geometryChecks:0,aggregateChecks:0};
  for(let m=2;m<=8;m++){
    const masks=subsets(2*m-1,m-2);
    for(let trial=0;trial<30;trial++){
      const w=Array.from({length:2*m},()=>1+rand()%100).sort((a,b)=>a-b), a=w[0], total=w.reduce((x,y)=>x+y,0);
      const bad=masks.filter(mask=>{let s=2*a;for(let j=0;j<2*m-1;j++)if(mask>>j&1)s+=w[j+1];return 2*s>total});
      for(let i=0;i<bad.length;i++)for(let j=i+1;j<bad.length;j++){check((bad[i]&bad[j])!==0,"bad disjoint");out.badPairs++}
      const good=masks.length-bad.length;
      check(good>=choose(2*m-2,m-2),"EKR bound");
      let A=0;for(let mask=0;mask<(1<<(2*m));mask++){let s=0,k=0;for(let j=0;j<2*m;j++)if(mask>>j&1){s+=w[j];k++}if(2*s<total)A+=(k%2?-1:1)*(total-2*s)}
      check(Math.abs(A)*(m-1)<=2*m*a*good,"coefficient multiplicity");
      if(m===2)check(A===-2*Math.min(2*a,Math.max(0,w[0]+w[1]+w[2]-w[3])),"four sign");
      out.coefficientChecks++;out.synthetic++;
    }
  }
  const N=901*901,spf=new Int32Array(N+1);for(let p=2;p<=N;p++)if(!spf[p]){for(let j=p;j<=N;j+=p)if(!spf[j])spf[j]=p}
  for(let n=80;n<=900;n+=20){out.physicalWindows++;let H=2*n+1, lhs=0,rhs=0;
    for(let t=n*n+1;t<(n+1)*(n+1);t++){
      out.physicalIntegers++;let v=t,ps=[],sf=true;while(v>1){let p=spf[v];v/=p;if(v%p===0){sf=false;break}ps.push(p)}
      if(!sf||ps.length<4||ps.length%2)continue;
      const m=ps.length/2,p=ps[0],T=BigInt(t),P=BigInt(p),B=BigInt(n+1);let good=0;
      for(const mask of subsets(2*m-1,m-2)){let d=P;for(let j=0;j<2*m-1;j++)if(mask>>j&1)d*=BigInt(ps[j+1]);if(d*d*P*P>T)continue;good++;out.physicalWitnesses++;check(d*P<B,"physical support");check(P**BigInt(m)<=B,"min bound");for(let j=0;j<2*m-1;j++)if(mask>>j&1)check(BigInt(ps[j+1])*P**BigInt(m-1)<=B,"other bound");out.geometryChecks++}
      check(good>=choose(2*m-2,m-2),"physical EKR");
      let A=0;for(let mask=0;mask<(1<<ps.length);mask++){let d=1,k=0;for(let j=0;j<ps.length;j++)if(mask>>j&1){d*=ps[j];k++}if(d*d<t)A+=(k%2?-1:1)*Math.log(t/(d*d))}
      const u=(t-n*n)/H,W=30*u*u*(1-u)*(1-u);
      const bound=2*m/(m-1)*Math.log(p)*good;check(Math.abs(A)<=bound+1e-9,"physical coefficient");
      lhs+=W*Math.abs(A);rhs+=W*bound;
    }
    check(lhs<=rhs+1e-7,"aggregate");out.aggregateChecks++;
  }
  return out;
}
console.log(JSON.stringify(run()));
