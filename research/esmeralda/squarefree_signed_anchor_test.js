function run(){
  const primes=[2,3,5,7,11,13,17,19,23,29,31];
  const assert=(b,m)=>{if(!b)throw Error(m)};
  function factors(x){const out=[];for(let p=2;p*p<=x;p++){if(x%p===0){let e=0;while(x%p===0){x/=p;e++}out.push([p,e])}}if(x>1)out.push([x,1]);return out}
  const sf=x=>factors(x).every(z=>z[1]===1);
  const mu=x=>sf(x)?(-1)**factors(x).length:0;
  const lam=x=>(-1)**factors(x).reduce((s,z)=>s+z[1],0);
  const binom=(r,k)=>{let b=1;if(k>r)return 0;for(let i=1;i<=k;i++)b=b*(r-i+1)/i;return b};
  const rough=(u,v,q)=>primes.filter(r=>r<=q&&(u%r===0||v%r===0)).length;
  const local2=(u,v,r)=>+(u%(r*r)===0)+ +(v%(r*r)===0)+ +(u%r===0&&v%r===0)- +(u%(r*r)===0&&v%r===0)- +(u%r===0&&v%(r*r)===0);
  const trunc=(u,v,q,D)=>{let s=0,tail=0;for(let a=1;a*a<=u*v;a++){if(u*v%(a*a)!==0||factors(a).some(z=>z[0]<=q))continue;if(a<=D)s+=mu(a);else tail+=Math.abs(mu(a))}return [s,tail]};
  let local=0,density=0,products=0,truncChecks=0,bonf=0,witnesses=0,windowChecks=0,tailChecks=0;
  for(let u=1;u<=120;u++)for(let v=1;v<=120;v++){
    for(const r of primes.slice(0,5)){assert(local2(u,v,r)===+(u*v%(r*r)===0),"local2");local++}
    for(const a of [1,2,3,5,6,7,10,15,21,30]){let z=1;for(const [r] of factors(a))z*=local2(u,v,r);assert(z===+(u*v%(a*a)===0),"product");products++}
    for(const q of [2,3,5,7]){const r=rough(u,v,q);for(const k of [2,4]){let P=0;for(let i=0;i<=k;i++)P+=(-1)**i*binom(r,i);assert(P>=+(r===0)&&P- +(r===0)<=binom(r,k),"bonf");bonf++}
      if(!r)for(const D of [1,3,10]){const [z,tail]=trunc(u,v,q,D);assert(Math.abs(+sf(u*v)-z)<=tail,"trunc");truncChecks++}
    }
  }
  for(const r of [2,3,5,7,11]){let c=0;for(let u=0;u<r*r;u++)for(let v=0;v<r*r;v++)c+=local2(u,v,r);assert(c===3*r*r-2*r,"density");density++}
  for(let n=20;n<=140;n+=3){
    let tailN=0;const D=3,Y=Math.floor(n**(2/3));for(let a=D+1;a<=n+1;a++)tailN+=Math.floor(((n+1)**2-1)/(a*a))-Math.floor(n*n/(a*a));
    let lo=0,hi=0;for(let a=D+1;a<=Y;a++)lo+=Math.floor(((n+1)**2-1)/(a*a))-Math.floor(n*n/(a*a));
    for(let m=1;m<=Math.floor(((n+1)**2-1)/((Y+1)**2));m++){let c=0;for(let a=Y+1;a<=n+1;a++)if(n*n<a*a*m&&a*a*m<(n+1)**2)c++;assert(c<=1,"large a");hi+=c;tailChecks++}assert(tailN===lo+hi,"tail split");tailChecks++;
    for(const p of [2,3,5,7])for(const q of [3,5,7,11])if(p<q){
      const d=p*q;for(const ell of [1,2,3])if(ell<p*p){
        let exact=0,projected=0,approx=0,error=0;
        for(let v=1;v<=n+1;v++){
          for(let u=Math.floor(n*n/(d*v))+1;u<=Math.floor(((n+1)**2-1)/(d*v));u++){
            if(ell*u>=d*v||ell*v>=d*u)continue;
            const t=d*u*v, x=t-n*n,H=2*n+1,w=30*x*x*(H-x)*(H-x),r=rough(u,v,q);
            assert(Number.isSafeInteger(w),"weight");witnesses++;
            if(r===0&&sf(u*v)){exact+=lam(v)*w;if(lam(u*v)===1)projected+=lam(u)*w}
            const [z,tail]=trunc(u,v,q,D);
            let P=0;for(let i=0;i<=2;i++)P+=(-1)**i*binom(r,i);
            approx+=lam(v)*w*z*P;error+=w*((r===0?tail:0)+Math.abs(z)*binom(r,2));
            assert([exact,projected,approx,error].every(Number.isSafeInteger),"aggregate");
          }
        }
        assert(exact===projected,"projector");assert(Math.abs(exact-approx)<=error,"window error");windowChecks++;
      }
    }
  }
  return {local,density,products,truncChecks,bonf,witnesses,windowChecks,tailChecks};
}
console.log(JSON.stringify(run(),null,2));
