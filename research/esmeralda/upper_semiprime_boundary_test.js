function run(){
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  const G=(a,b)=>b?G(b,a%b):a;
  const lcm=(a,b)=>a/G(a,b)*b;
  const assert=(x,m)=>{if(!x)throw Error(m)};
  const isPrime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
  const primes=Array.from({length:5000},(_,i)=>i+2).filter(isPrime);
  function fac(x){let f=[];for(let p=2;p*p<=x;p++){if(x%p)continue;let e=0;while(x%p===0){x/=p;e++}f.push([p,e])}if(x>1)f.push([x,1]);return f}
  function divisors(f){let ds=[[1,1]];for(const [p,e] of f){const old=ds;ds=[];for(const [d,s] of old)for(let j=0;j<=e;j++)ds.push([d*p**j,s*(j%2?-1:1)])}return ds}
  let identities=0,plateaux=0,nonplateaux=0,negative=0,diagonals=0,weights=0,floorChecks=0,sieveChecks=0,physical=0;
  for(let a=1;a<=16;a++)for(const p of primes.filter(p=>p>a&&p<=73))for(const q of primes.filter(q=>q>p&&q<=503)){
    const t=a*a*p*q, ds=divisors(fac(t)), sq=divisors(fac(a*a));
    let num=1n,den=1n;
    for(const [d,s] of ds)if(d*d<t){const T=BigInt(t),D=BigInt(d*d);if(s>0){num*=T;den*=D}else{num*=D;den*=T}}
    let rn=num,rd=den*BigInt(p*p);
    const B=BigInt(a)**BigInt(2*sq.length);
    assert(rn<=rd*B&&rd<=rn*B,"log-error "+[a,p,q]);
    assert(sq.reduce((s,d)=>s+d[1],0)===1,"square sum");
    identities++;
    if(q>=p*a*a){assert(rn===rd,"plateau");plateaux++}else nonplateaux++;
    if(num<den)negative++;
  }
  const mob=x=>{let f=fac(x);return f.some(z=>z[1]>1)?0:(f.length%2?-1:1)};
  const phi=x=>fac(x).reduce((v,z)=>v/z[0]*(z[0]-1),x);
  for(let D=2;D<=22;D++){
    let L=1n,B=1n;
    for(let i=1;i<=D;i++){if(mob(i))L=lcm(L,BigInt(phi(i)));B=lcm(B,BigInt(i))}
    let S=0n;for(let i=1;i<=D;i++)if(mob(i))S+=L/BigInt(phi(i));
    let w=Array(D+1).fill(0n);
    for(let i=1;i<=D;i++){
      for(let r=i;r<=D;r+=i)if(mob(r))w[i]+=BigInt(i*mob(r/i)*mob(r))*L/BigInt(phi(r));
      assert(w[i]<=S&&w[i]>=-S,"weight bound");weights++;
    }
    assert(w[1]===S,"normalization");
    let diag=0n;
    for(let i=1;i<=D;i++)for(let j=1;j<=D;j++)diag+=w[i]*w[j]*(B/lcm(BigInt(i),BigInt(j)));
    assert(diag===S*L*B,"diagonal");diagonals++;
    const ns=[64,127,256,511,1024];
    for(const n of ns)for(const a of [1,2,3,5,8]){
      const H=2*n+1;
      for(const [lo,hi] of [[Math.floor(n*.7),n],[Math.floor(n*.9),n],[Math.floor(n*.8),Math.floor(n*.95)]]){
        let ps=primes.filter(p=>p>lo&&p<=hi);
        for(const [X,Y] of [[n*n,n*n+H],[n*n+Math.floor(H/3),n*n+Math.floor(2*H/3)]]){
          let direct=0n,expanded=0n,target=0n;
          for(const p of ps){
            const weight=BigInt(1+p%13),b=a*a*p;
            for(let v=Math.floor(X/b)+1;v<=Math.floor(Y/b);v++){
              let z=0n;for(let i=1;i<=D;i++)if(v%i===0)z+=w[i];
              direct+=weight*z*z;
              if(v>D&&isPrime(v)){target+=weight*S*S;physical++}
            }
            for(let i=1;i<=D;i++)for(let j=1;j<=D;j++)if(w[i]&&w[j]){
              const m=b*Number(lcm(BigInt(i),BigInt(j)));
              expanded+=weight*w[i]*w[j]*BigInt(Math.floor(Y/m)-Math.floor(X/m));floorChecks++;
            }
          }
          assert(expanded===direct,"floor expansion");
          assert(target<=direct,"sieve majorant");sieveChecks++;
        }
      }
    }
  }
  return {identities,plateaux,nonplateaux,negative,diagonals,weights,floorChecks,sieveChecks,physical};
}

if (typeof console !== 'undefined') console.log(JSON.stringify(run()));
