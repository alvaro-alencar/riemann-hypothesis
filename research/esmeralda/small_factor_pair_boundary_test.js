function run(){
  const assert=(b,s)=>{if(!b)throw Error(s)};
  let rng=93017;const rand=n=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%n};
  const pop=x=>{let a=0;while(x){x&=x-1;a++}return a};
  const C=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return Math.round(a)};
  const isqrt=n=>{if(n<2n)return n;let x=n,y=(x+1n)/2n;while(y<x){x=y;y=(x+n/x)/2n}return x};
  function primes(N){const a=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!a[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)a[j]=1}return p}
  let physical=0,divisorTerms=0,nonzero=0,dominant=0,bandChecks=0,exactFloors=0,inclusionChecks=0,momentChecks=0,momentTerms=0;
  const ps=primes(1300);
  function testPhysical(p){
    let t=p.reduce((a,b)=>a*BigInt(b),1n),r=p.length,n=isqrt(t),ex=p.map(()=>0);
    for(let s=0;s<(1<<r);s++){
      let h=1n;for(let i=0;i<r;i++)if(s>>i&1)h*=BigInt(p[i]);divisorTerms++;
      if(h*h<t){let sg=(-1)**pop(s);for(let i=0;i<r;i++)ex[i]+=sg*(s>>i&1?-1:1)}
    }
    let num=1n,den=1n;
    for(let i=0;i<r;i++)if(ex[i]>0)num*=BigInt(p[i])**BigInt(ex[i]);else den*=BigInt(p[i])**BigInt(-ex[i]);
    let hi=num>den?num:den,lo=num>den?den:num;
    assert(hi<=lo*BigInt(p[0])**BigInt(2*C(r-2,r/2-1)),"coefficient bound");
    const q=BigInt(p[r-1]),a=BigInt(p[r-2]),d=t/(a*q);
    if(q*q>t){assert(num===den,"dominant cancellation");dominant++;}
    if(num!==den){
      nonzero++;assert(q*q<t,"nonzero support");
      assert(a*d>n&&a*a*d<(n+1n)**2n,"adaptive pair band");
      // The relaxed band requires R<a<=B, with R=n/d and B=(n+1)/sqrt(d).
      assert(a*d>n&&d*a*a<=(n+1n)**2n,"band inequalities");bandChecks++;
    }
    physical++;
  }
  for(let r=4;r<=10;r+=2){
    for(let j=0;j<70;j++){
      const s=new Set();while(s.size<r)s.add(ps[rand(ps.length)]);testPhysical([...s].sort((a,b)=>a-b));
    }
    for(let j=0;j<20;j++){
      const s=new Set();while(s.size<r-2)s.add(ps[rand(15)]);const l=[...s].sort((a,b)=>a-b);
      let a=ps[ps.length-1-j],b=ps[ps.length-22-j];testPhysical([...l,b,a]);
      testPhysical([...l,ps[20+j],a]);
    }
  }
  // Finite arithmetic checks with deliberately broader d range than asymptotic n^(.01).
  for(const n of [80,101,200,257,500])for(const d of [1,2,6,15,30]){
    const X=n*n,H=2*n+1,N=n+1,R0=Math.floor(n/d)+1;
    let B=0;while(d*(B+1)**2<=N*N)B++;
    for(const [Y1,Y2] of [[X,X+H],[X+3,X+Math.floor(H/3)],[X+Math.floor(H/2),X+H-2]]){
      function floors(q1,q2){let s=0;for(let a=R0;a<=B;a++)if(a%q1===0)s+=Math.floor(Y2/(d*a*q2))-Math.floor(Y1/(d*a*q2));return s}
      for(let q1=1;q1<=8;q1++)for(let q2=1;q2<=8;q2++){
        let direct=0;
        for(let a=R0;a<=B;a++)if(a%q1===0)for(let b=q2;b*d*a<=Y2;b+=q2)if(b*d*a>Y1)direct++;
        assert(floors(q1,q2)===direct,"floor count");exactFloors++;
      }
      for(const factors of [[2],[3],[2,3],[2,5],[2,3,5]]){
        const e=factors.reduce((a,b)=>a*b,1);let direct=0;
        for(let a=R0;a<=B;a++)for(let b=Math.floor(Y1/(d*a))+1;b*d*a<=Y2;b++)if(a*b%e===0)direct++;
        let sum=0;
        function expand(i,q1,q2,sg){if(i===factors.length){sum+=sg*floors(q1,q2);return}let p=factors[i];expand(i+1,q1*p,q2,sg);expand(i+1,q1,q2*p,sg);expand(i+1,q1*p,q2*p,-sg)}
        expand(0,1,1,1);assert(sum===direct,"dimension two inclusion");inclusionChecks++;
      }
    }
  }
  // Exact weighted symmetric-sum expansion with artificial integer masses and positive log surrogates.
  for(let rep=0;rep<100;rep++){
    const N=10,weights=Array.from({length:N},()=>1+rand(5)),logs=Array.from({length:N},(_,i)=>i+1);
    for(let j=0;j<N-1;j++)for(let k=1;k<=Math.min(5,N-j-1);k++){
      let exact=0n,unweighted=0n,moment=0n;
      const M=N-j-1;
      for(let mask=0;mask<(1<<M);mask++)if(pop(mask)===k){
        let mass=1n,l=0n;
        for(let v=0;v<M;v++)if(mask>>v&1){mass*=BigInt(weights[j+1+v]);l+=BigInt(logs[j+1+v]);}
        unweighted+=mass;moment+=mass*l;exact+=mass*(BigInt(logs[j])+l);momentTerms++;
      }
      let L=0n,U=0n;for(let i=j+1;i<N;i++){L+=BigInt(weights[i]);U+=BigInt(weights[i]*logs[i]);}
      let fact=1n;for(let i=2;i<=k;i++)fact*=BigInt(i);
      assert(exact===BigInt(logs[j])*unweighted+moment,"moment identity");
      assert(fact*unweighted<=L**BigInt(k),"symmetric sum bound");
      assert(fact*moment<=BigInt(k)*U*L**BigInt(k-1),"one weighted index bound");momentChecks++;
    }
  }
  return {physical,divisorTerms,nonzero,dominant,bandChecks,exactFloors,inclusionChecks,momentChecks,momentTerms};
}
console.log(JSON.stringify(run(),null,2));
