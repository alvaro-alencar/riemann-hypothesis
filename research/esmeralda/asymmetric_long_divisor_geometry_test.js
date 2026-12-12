function run(){
  const assert=(v,m)=>{if(!v)throw Error(m)};
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const spf=N=>{const a=new Uint32Array(N+1);for(let p=2;p<=N;p++)if(!a[p]){a[p]=p;if(p*p<=N)for(let j=p*p;j<=N;j+=p)if(!a[j])a[j]=p}return a};
  const root=(n,k)=>{const target=BigInt(n)**BigInt(k);let lo=1,hi=k>100?n*n:n;while(lo<hi){let mid=Math.floor((lo+hi+1)/2);if(BigInt(mid)**100n<=target)lo=mid;else hi=mid-1}return lo};
  let geometries=0,checks=0,exponentChecks=0,examples=[],table=[];
  const den=400000,d=464000,r=328000,l=130000,p=132000,eps=4,eta=1;
  const exponents=[d-l/2,3*d/4+(den+l-r)/4,5*d/4-(den+r)/4];
  for(let e of exponents){assert(e+2*eps<den-eta,"nonzero-mode exponent");exponentChecks++}
  assert(l<p,"block shorter than p");exponentChecks++;
  for(const [num,div] of [[1,9],[3,20],[4,25],[1,6],[1,5]]){
    assert((5*num<div-num)===(6*num<div),"frontier");exponentChecks++;
  }
  for(const n of [4096,16384,65536,262144,1048576,1048583]){
    const X=n*n,H=2*n+1,B=X+H,a=spf(n+1),isPrime=x=>x>=2&&x<a.length&&a[x]===x;
    const lower=k=>{const f=root(n,k);return BigInt(f)**100n===BigInt(n)**BigInt(k)?f:f+1};
    const pl=lower(33),ph=root(n,34),ql=lower(82),qh=root(n,83),cap=root(n,116);
    const ps=[],qs=[];for(let p=pl;p<=ph;p++)if(isPrime(p))ps.push(p);for(let q=ql;q<=qh;q++)if(isPrime(q))qs.push(q);
    const sf=j=>{while(j>1){const p=a[j];j/=p;if(j%p===0)return false;}return true};
    const squarefree=(p,q,j)=>j%p!==0&&j%q!==0&&sf(j);
    const forward=[],reverse=[];
    const weight=t=>30n*BigInt(t-X)**2n*BigInt(B-t)**2n;
    const lowPow=BigInt(n)**115n,highPow=BigInt(n)**116n;
    for(const p of ps)for(const q of qs){
      const d=p*q;if(d>cap)continue;
      assert(BigInt(d)**100n>=lowPow&&BigInt(d)**100n<=highPow,"product band");geometries++;
      for(let j=Math.floor(X/d)+1;j<=Math.floor((B-1)/d);j++)forward.push([p,q,j]);
    }
    for(const p of ps)for(let j=Math.floor(X/(p*qh))+1;j<=Math.floor((B-1)/(p*ql));j++){
      const lo=Math.max(ql,Math.floor(X/(p*j))+1),hi=Math.min(qh,Math.floor((B-1)/(p*j)),Math.floor(cap/p));
      for(let q=lo;q<=hi;q++)if(isPrime(q))reverse.push([p,q,j]);
    }
    const key=x=>x.join(":");const keys=new Set(reverse.map(key));
    assert(keys.size===reverse.length&&forward.length===reverse.length,"traversal counts");checks++;
    for(const x of forward){assert(keys.has(key(x)),"independent traversal");checks++}
    for(const Q of [1,6,30,101]){
      let W=0n,V=0n,Wreverse=0n,Vreverse=0n,triples=0,weightedMain=0;
      for(const p of ps)for(const q of qs)if(p*q<=cap&&gcd(p*q,Q)===1)weightedMain+=1/((p+1)*(q+1));
      for(const [p,q,j] of forward){
        const t=p*q*j;assert(t>X&&t<B&&j<a.length,"physical range");checks++;
        if(gcd(t,Q)!==1||!squarefree(p,q,j))continue;
        W+=weight(t);V+=weight(t)*BigInt((p%5-2)*(q%7-3));
        if(isPrime(j)){
          assert(p<q&&q<j&&j<=n,"triple ordered");checks++;
          for(const d of [p*q,p*j,q*j]){assert(BigInt(d)**10n>BigInt(n)**11n,"invisible at stage70");geometries++}
          triples++;
          if(Q===1&&examples.length<5)examples.push({n,t,p,q,j});
        }
      }
      for(const [p,q,j] of reverse)if(gcd(p*q*j,Q)===1&&squarefree(p,q,j)){
        Wreverse+=weight(p*q*j);Vreverse+=weight(p*q*j)*BigInt((p%5-2)*(q%7-3));
      }
      assert(W===Wreverse&&V===Vreverse,"exact signed/unsigned BigInt weights");checks+=2;
      const norm=Number(BigInt(H)**4n)*H;
      let rho=6/Math.PI**2;for(let x=2;x<=Q;x++)if(Q%x===0&&isPrime(x))rho*=x/(x+1);
      table.push({n,Q,ps:ps.length,qs:qs.length,incidences:forward.length,triples,M:Number(W)/norm,main:rho*weightedMain});
    }
  }
  return {geometries,checks,exponentChecks,exponents,examples,table};
}
console.log(JSON.stringify(run(),null,2));
