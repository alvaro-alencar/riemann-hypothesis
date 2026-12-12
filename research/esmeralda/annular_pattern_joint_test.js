// Etapa 81: exact finite checks, no asymptotic certification.
function run(){
  const abs=x=>x<0n?-x:x,sgn=x=>x>0n?1n:x<0n?-1n:0n;
  const check=(x,m)=>{if(!x)throw Error(m)};
  const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
  const add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const fact=t=>{let f=[],v=t;for(let p=2;p*p<=v;p++)if(v%p===0){v/=p;if(v%p===0)return null;f.push(p)}if(v>1)f.push(v);return f};
  const divs=f=>{let d=[1];for(const p of f)d=d.concat(d.map(a=>a*p));return d};
  const primes=[2,3,5,7,11,13,17,19,23,29];
  const out={windows:0,configurations:0,records:0,coefficientChecks:0,pointwiseChecks:0,injectivityChecks:0,expansionChecks:0,dualityChecks:0,witnessChecks:0,semiprimeChecks:0,budgetChecks:0};
  const subsets=(m,cb)=>{for(let s=m;;s=(s-1)&m){cb(s);if(!s)break}};
  for(let k=2;k<=1001;k++){
    // b/delta = 1/[4(k+1)], c/delta = 1/[8k²+12].
    const K=BigInt(k)*BigInt(k), a=4n*BigInt(k+1), b=8n*K+12n;
    check(b>a && BigInt(k+1)*4n===a && 2n*BigInt(k)<=a,"budget");
    out.budgetChecks+=3;
  }
  for(let n=50;n<=200;n+=5){
    out.windows++;
    const H=2*n+1, X=n*n, raw=[];
    for(let t=X+1;t<X+H;t++){
      const f=fact(t);if(!f)continue;
      const d=divs(f), L=f.reduce((s,p)=>s+BigInt(p%13+1),0n);
      let A=[0n,0n];
      for(let mask=0;mask<(1<<f.length);mask++){
        let v=1,l=0n;
        for(let i=0;i<f.length;i++)if(mask&(1<<i)){v*=f[i];l+=BigInt(f[i]%13+1)}
        if(v<=n){let s=pop(mask)%2?-1n:1n;A[0]+=s;A[1]+=s*(L-2n*l)}
      }
      if(f.length===2)check(A[1]===2n*BigInt(f[0]%13+1),"semi sign");
      if(f.length>1&&f.length%2)check(A[1]===0n,"odd projection");
      let i=BigInt(t-X),h=BigInt(H);
      raw.push({t,f,d,A,W:30n*i*i*(h-i)*(h-i)});
    }
    for(const [y,z] of [[2,13],[3,19],[5,29]])for(const Q of [1,7,35])for(const j of [0,1]){
      const P=primes.filter(p=>p>y&&p<=z), full=(1<<P.length)-1;
      const prod=Array.from({length:full+1},(_,s)=>P.reduce((a,p,i)=>s&(1<<i)?a*p:a,1));
      const rec=raw.filter(o=>o.f[0]>y&&gcd(o.t,Q)===1).map(o=>{
        const S=P.reduce((s,p,i)=>o.t%p===0?s|(1<<i):s,0);
        const Ds=divs(o.f.filter(p=>p>z)).filter(d=>d<=2000);
        return {...o,S,Ds,m:o.W*o.A[j]};
      });
      out.records+=rec.length;
      const rows=new Map(),B=new Map(),ext=new Map(),unique=new Map(),semi=new Map(),neg=new Map();
      for(const o of rec)for(const D of o.Ds){
        if(!rows.has(D))rows.set(D,new Map());
        add(rows.get(D),o.S,o.m);add(B,D,o.m);
        if(j===1&&o.S!==0){
          const key=D+":"+o.S;
          if(o.f.length===2)add(semi,key,o.m);
          if(o.m<0n)add(neg,key,-o.m);
        }
        subsets(o.S,a=>{
          let d=D*prod[a],key=D+":"+a;
          check(!unique.has(d)||unique.get(d)===key,"nonunique support");
          unique.set(d,key);add(ext,d,o.m);out.injectivityChecks++;
        });
      }
      for(let k=0;k<=3;k++){
        out.configurations++;
        let tv=0n, truncated=0n, exact=0n, pointError=0n, witnessMajor=0n, marginBound=0n;
        const funcs=new Map(), coeffs=new Map();
        for(const [D,m] of rows){
          let F=new Map(),c=new Map();
          for(let S=0;S<=full;S++){
            const v=(m.get(S)||0n)-(S===0?(B.get(D)||0n):0n);
            tv+=abs(v);F.set(S,sgn(v));
            if(j===1&&S!==0){
              const key=D+":"+S,p=semi.get(key)||0n,q=neg.get(key)||0n;
              check((p>q?p-q:0n)<=(v>0n?v:0n),"semi compensation");out.semiprimeChecks++;
            }
          }
          funcs.set(D,F);coeffs.set(D,c);
          for(let a=0;a<=full;a++){
            let v=0n;subsets(a,s=>{v+=(pop(a^s)%2?-1n:1n)*F.get(s)});
            check(abs(v)<=2n**BigInt(pop(a)),"coefficient");out.coefficientChecks++;
            c.set(a,v);
            if(a!==0&&pop(a)<=k){const m=ext.get(D*prod[a])||0n;truncated+=v*m;marginBound+=2n**BigInt(k)*abs(m)}
          }
          check(c.get(0)===F.get(0),"constant");
        }
        for(const o of rec){
          let r=pop(o.S),w=0;
          subsets(o.S,s=>{if(pop(s)===k+1){w++;const b=prod[s];check(o.t%b===0&&fact(o.t/b)!==null,"witness");out.witnessChecks++}});
          check((r>k)===(w>0),"witness iff");
          for(const D of o.Ds){
            const F=funcs.get(D),c=coeffs.get(D);
            let T=0n;subsets(o.S,a=>{if(pop(a)<=k)T+=c.get(a)});
            const E=F.get(o.S)-T;
            check(r>k||E===0n,"exact small patterns");
            check(abs(E)<=2n*3n**BigInt(r),"point bound");
            exact+=o.m*(T-F.get(0));pointError+=abs(o.m*E);
            witnessMajor+=abs(o.m)*2n*3n**BigInt(r)*BigInt(w);
            out.pointwiseChecks++;
          }
        }
        check(exact===truncated,"joint expansion");out.expansionChecks++;
        check(abs(truncated)<=marginBound&&abs(tv-truncated)<=pointError&&pointError<=witnessMajor&&tv<=marginBound+witnessMajor,"duality bound");out.dualityChecks++;
      }
    }
  }
  return out;
}
console.log(JSON.stringify(run()));
