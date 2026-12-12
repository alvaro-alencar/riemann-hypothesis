function run(){
  const ok=(b,msg)=>{if(!b)throw Error(msg)};
  const abs=a=>a<0n?-a:a;
  function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
  const lcm=(a,b)=>a/gcd(a,b)*b;
  function f(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
  const add=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
  const neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b));
  const mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]);
  const div=(a,b)=>f(a[0]*b[1],a[1]*b[0]);
  const lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
  const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const num=a=>Number(a[0])/Number(a[1]);
  const ceilScaled=(a,k)=>(a[0]*k+a[1]-1n)/a[1];
  const muPhi=x=>{let m=x,s=1,ph=x;for(let p=2;p*p<=m;p++)if(m%p===0){let j=0;while(m%p===0){m/=p;j++}ph=ph/p*(p-1);s=j>1?0:-s;}if(m>1){ph=ph/m*(m-1);s=-s}return [s,ph]};
  const primes=n=>{let a=new Uint8Array(n+1),r=[];for(let i=2;i<=n;i++)if(!a[i]){r.push(i);for(let j=i*i;j<=n;j+=i)a[j]=1}return r};
  const cache=new Map();
  let diagonals=0,weights=0,expansions=0,rough=0,coverage=0,geometries=0,semis=0,budgets=0;
  function sieve(L){
    if(cache.has(L))return cache.get(L);
    let G=f(0),g=[f(0)];
    for(let i=1;i<=L;i++){let [m,ph]=muPhi(i);g.push(f(m*m,ph));G=add(G,g[i])}
    let lam=[f(0)];
    for(let i=1;i<=L;i++){
      let [m,ph]=muPhi(i),a=f(0);
      for(let j=1;j*i<=L;j++)if(gcd(BigInt(i),BigInt(j))===1n)a=add(a,g[j]);
      lam.push(div(mul(f(m*i,ph),a),G));ok(!lt(f(1),f(abs(lam[i][0]),lam[i][1])),"weight");weights++;
    }
    ok(eq(lam[1],f(1)),"lambda1");
    let den=lam.reduce((s,a)=>lcm(s,a[1]),1n),li=lam.map(a=>a[0]*(den/a[1])),al=new Map();
    for(let i=1;i<=L;i++)for(let j=1;j<=L;j++){let d=Number(lcm(BigInt(i),BigInt(j)));al.set(d,(al.get(d)||0n)+li[i]*li[j])}
    let diag=f(0);for(let [d,a] of al)diag=add(diag,f(a,den*den*BigInt(d)));
    ok(eq(diag,div(f(1),G)),"diagonal");diagonals++;
    const out={G,den,li,al};cache.set(L,out);return out;
  }
  for(let L=1;L<=24;L++)sieve(L);
  const delta=f(69,1000),c=sub(f(2,3),delta),b=add(f(2,3),delta),eps=f(1,1000);
  function level(z){return sub(sub(f(1,2),div(z,f(3))),eps)}
  let J=f(0),V=f(0);
  for(let k=1;k<=64;k++){
    let a=add(c,mul(sub(b,c),f(k-1,64))),z=add(c,mul(sub(b,c),f(k,64)));
    let A=sub(a,c),Z=sub(z,c);
    J=add(J,div(sub(mul(Z,Z),mul(A,A)),mul(mul(f(6),delta),mul(a,level(z)))));
    let x=add(f(1,2),f(k,256));
    V=add(V,div(f(2,256),level(x)));
    for(let u of [z,x]){
      let v=mul(f(2),level(u));
      let ex=[add(f(1,2),add(div(u,f(2)),div(v,f(4)))),add(f(1,4),add(div(u,f(2)),mul(f(3,4),v))),add(u,div(v,f(2))),sub(add(u,v),f(1,2))];
      for(let E of ex){ok(!lt(f(1999,2000),E),"RS exponent");budgets++}
    }
  }
  ok(lt(J,f(2491,10000)),"triple rational constant");ok(lt(V,f(1737,1000)),"semiprime rational constant");budgets+=2;
  // For actual finite diagnostics only: bands and level floors from floating logs.
  function band(u,a,b){let k=Math.max(1,Math.min(64,Math.ceil((u-a)/(b-a)*64)));let z=a+(b-a)*k/64;return z;}
  let table=[];
  for(let n of [128,256,512,1024,2048,4096,8192,16384,32768]){
    let X=n*n,H=2*n+1,B=X+H,ps=primes(n),rem=Array.from({length:H-1},(_,i)=>X+i+1),fac=rem.map(()=>[]);
    for(let p of ps)for(let t=(Math.floor(X/p)+1)*p;t<B;t+=p){let i=t-X-1;while(rem[i]%p===0){rem[i]/=p;fac[i].push(p)}}
    for(let i=0;i<rem.length;i++)if(rem[i]>1)fac[i].push(rem[i]);
    const wn=t=>{let j=BigInt(t-X),h=BigInt(H);return 30n*j*j*(h-j)*(h-j)};
    let norm=Number(BigInt(H)**4n),logn=Math.log(n),tMass=0,tCover=0,sMass=0,tCount=0,sCount=0;
    for(let i=0;i<fac.length;i++){
      let fs=fac[i],t=X+i+1;
      if(fs.length===3&&new Set(fs).size===3){
        // exact pq>n^(3793/3000), p<=q<=r
        if(BigInt(fs[0]*fs[1])**3000n<=BigInt(n)**3793n)continue;
        let active=fs.filter(p=>BigInt(p)**3000n>BigInt(n)**1793n);
        let product=active.reduce((s,p)=>s*BigInt(p),1n);
        ok(product**3000n>BigInt(n)**BigInt(1793*active.length+621),"coverage exact");coverage++;
        for(let p of fs){ok(BigInt(p)**3000n*BigInt(B)**3000n>BigInt(n)**7586n,"lower geo");ok(BigInt(p)**3000n*BigInt(n)**3793n<BigInt(B)**3000n,"upper geo");geometries+=2}
        let W=Number(wn(t))/norm;
        tMass+=W;tCount++;
        for(let p of active){let u=Math.log(p)/logn,z=band(u,num(c),num(b)),L=Math.floor(n**(.5-z/3-.001));ok(fs.filter(q=>q!==p).every(q=>q>L),"triple cofactor rough");rough++;tCover+=W*(u-num(c))/(3*num(delta))}
      }
      if(fs.length===2&&fs[0]!==fs[1]){
        let p=BigInt(fs[0]);
        if(p*p<BigInt(n)||p**4n>BigInt(n)**3n)continue;
        ok(fs[0]<=n&&fs[1]>n,"semiprime complementary factor");
        let u=Math.log(fs[0])/logn,z=band(u,.5,.75),L=Math.floor(n**(.5-z/3-.001));
        ok(fs[1]>L,"semiprime rough");rough++;semis++;
        sMass+=Number(wn(t))/norm*2*Math.log(fs[0]);sCount++;
      }
    }
    let trial=0;
    if(n<=4096)for(let p of ps){
      let u=Math.log(p)/logn;if(u<.5||u>.75)continue;
      for(let [lo,hi] of [[.5,.75],[num(c),num(b)]]){
        if(u<lo||u>hi)continue;
        let z=band(u,lo,hi),L=Math.max(1,Math.floor(n**(.5-z/3-.001))),{den,li,al}=sieve(L);
        let lhs=0n,rhs=0n;
        for(let t=(Math.floor(X/p)+1)*p;t<B;t+=p){
          let m=t/p,a=0n;for(let j=1;j<=L;j++)if(m%j===0)a+=li[j];
          lhs+=wn(t)*a*a;
          if(primes(L).every(q=>m%q!==0)){ok(a===den,"unit on rough cofactor");rough++}
        }
        for(let [a,v] of al)for(let t=(Math.floor(X/(p*a))+1)*p*a;t<B;t+=p*a)rhs+=wn(t)*v;
        ok(lhs===rhs,"weighted expansion");expansions++;trial++;
      }
    }
    ok(tMass<=tCover+1e-9,"weighted coverage numerical");
    table.push({n,tCount,sCount,T:tMass*logn/H,cover:tCover*logn/H,E:sMass/H,expansions:trial})
  }
  return {diagonals,weights,expansions,rough,coverage,geometries,semis,budgets,Jup:ceilScaled(J,1000000000n).toString(),Vup:ceilScaled(V,1000000000n).toString(),table};
}
console.log(JSON.stringify(run(),null,2));
