// Etapa 62: testes finitos, sem dependencias. node short_prime_marginal_test.js
function run() {
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const check=(v,msg)=>{if(!v)throw Error(msg)};
  const out=[]; let integers=0, comparisons=0, lowSector=0;
  for(const n of [32,64,128,256,512,1024,4096,16384,65536]){
    const X=n*n,H=2*n+1, B=X+H, N=H-1;
    const sieve=new Uint8Array(n+1), primes=[];
    for(let p=2;p<=n;p++)if(!sieve[p]){
      primes.push(p);for(let j=p*p;j<=n;j+=p)sieve[j]=1;
    }
    const rem=Float64Array.from({length:N},(_,i)=>X+i+1);
    const factors=Array.from({length:N},()=>[]);
    for(const p of primes)for(let t=Math.ceil((X+1)/p)*p;t<B;t+=p){
      const i=t-X-1;let k=0;
      while(rem[i]%p===0){rem[i]/=p;k++}
      check(k>0,"factor");factors[i].push([p,k]);
    }
    const den=BigInt(H)**4n;
    const weights=Array.from({length:N},(_,i)=>30n*BigInt(i+1)**2n*BigInt(H-i-1)**2n);
    for(let i=0;i<N;i++){
      if(rem[i]>1){check(rem[i]>n,"long");factors[i].push([rem[i],1])}
      const f=factors[i];let product=1;
      for(const [p,k] of f)product*=p**k;
      check(product===X+i+1,"reconstruction");integers++;
      if(f.length<=3&&f.every(x=>x[1]===1)){
        const K=f.filter(x=>x[0]<=n).length, L=Number(f.at(-1)[0]>n);
        check(K===f.length-L,"short sector");lowSector++;
      }
    }
    for(const Q of [1,30,210]){
      const bands=[[2,n],[Math.ceil(n/2),n],[Math.ceil(n/4),Math.ceil(n/2)-1]];
      const direct=bands.map(()=>0n), mult=bands.map(()=>0n);
      let short=0n, long=0n,total=0n,powers=0n;
      let longLog=0, sumW=0;
      for(let i=0;i<N;i++){
        const t=X+i+1;if(gcd(t,Q)!==1)continue;
        const W=weights[i], w=Number(W)/Number(den);sumW+=w;
        for(const [p,k] of factors[i]){
          const v=W*BigInt(p)*BigInt(k);total+=v;
          if(p<=n){
            short+=v;
            for(let j=0;j<bands.length;j++)if(p>=bands[j][0]&&p<=bands[j][1])direct[j]+=W;
          }else{long+=v;longLog+=w*Math.log(p)}
        }
      }
      let rho=1;for(const p of [2,3,5,7])if(Q%p===0)rho*=1-1/p;
      let harmonic=0,logHarmonic=0;
      for(const p of primes)if(Q%p!==0 || Q===1){
        // p does not divide Q (Q=1 always passes).
        harmonic+=1/p;logHarmonic+=Math.log(p)/(p-1);
        for(let t=Math.ceil((X+1)/p)*p;t<B;t+=p)if(gcd(t,Q)===1){
          const W=weights[t-X-1];
          for(let j=0;j<bands.length;j++)if(p>=bands[j][0]&&p<=bands[j][1])mult[j]+=W;
        }
        for(let d=p;d<B;d*=p){
          for(let t=Math.ceil((X+1)/d)*d;t<B;t+=d)if(gcd(t,Q)===1)powers+=weights[t-X-1]*BigInt(p);
          if(d>=(B-1)/p)break;
        }
      }
      for(let j=0;j<bands.length;j++){check(direct[j]===mult[j],"band");comparisons++}
      check(short===powers,"prime powers");check(total===short+long,"log additive");comparisons+=2;
      const K=Number(direct[0])/Number(den);
      out.push({n,Q,KErrorScaled:(K-H*rho*harmonic)*Math.log(n)/H,
        longErrorScaled:(longLog-H*rho*(2*Math.log(n)-logHarmonic))/H,
        totalWeightError:sumW-H*rho});
    }
  }
  return {integers,comparisons,lowSector,rows:out};
}
if(typeof module!=="undefined" && require.main===module)console.log(JSON.stringify(run(),null,2));
