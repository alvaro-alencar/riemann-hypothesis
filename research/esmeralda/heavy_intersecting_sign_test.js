function run(){
  const ok=(x,msg)=>{if(!x)throw Error(msg)};
  const C=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return Math.round(r)};
  const pop=s=>{let k=0;for(;s;s&=s-1)k++;return k};
  const cache=new Map();
  function lattice(N){
    if(cache.has(N))return cache.get(N);
    let chains=[[0]];
    for(let i=0;i<N;i++){let next=[],b=1<<i;for(const c of chains){next.push([...c,c[c.length-1]|b]);if(c.length>1)next.push(c.slice(0,-1).map(s=>s|b));}chains=next;}
    const rank=Array.from({length:1<<N},(_,s)=>pop(s)),mid=rank.map((v,s)=>v===N/2-1?s:-1).filter(s=>s>=0);
    const result={chains,rank,mid};cache.set(N,result);return result;
  }
  function sums(w){let s=new Float64Array(1<<w.length);for(let j=1;j<s.length;j++){const b=j&-j;s[j]=s[j^b]+w[31-Math.clz32(b)]}return s;}
  function products(p){let s=Array(1<<p.length).fill(1n);for(let j=1;j<s.length;j++){const b=j&-j;s[j]=s[j^b]*BigInt(p[31-Math.clz32(b)])}return s;}
  const report={integerVectors:0,directTerms:0,intersections:0,chainChecks:0,injections:0,sharpVectors:0,strictVersus89:0,physicalVectors:0,physicalTerms:0,physicalIntersections:0,physicalWitnesses:0,primeExamples:[]};
  function integer(w,sharp=false){
    const m=w.length/2,N=2*m-2,k=m-2,sigma=(-1)**(m-1),a=w[0],b=w[1],T=w.reduce((x,y)=>x+y,0),L=T-a-b,{chains,rank,mid}=lattice(N),s=sums(w.slice(2)),all=sums(w),Fmax=C(N-1,k-1);
    let A=0;for(let j=0;j<all.length;j++)A+=(-1)**pop(j)*Math.max(0,T-2*all[j]);
    const cap=j=>Math.max(0,Math.min(2*a,2*(a+b+s[j])-T)),F=mid.filter(j=>cap(j)>0),weighted=2*F.reduce((v,j)=>v+cap(j),0);
    ok(F.length<=Fmax,"EKR");
    for(let i=0;i<F.length;i++)for(let j=0;j<i;j++){ok(F[i]&F[j],"intersection");report.intersections++}
    let via=0,op=0;const use=new Map();
    for(const c of chains){
      let v=0,active=[];
      for(const j of c){const q=Math.max(0,Math.min(2*a,a+b-Math.abs(L-2*s[j])));v+=(-1)**rank[j]*q;if(q>0&&(-1)**rank[j]===-sigma)active.push([j,q]);}
      ok(active.length<=1,"unique opposite term");via+=v;
      const o=Math.max(0,-sigma*v);op+=o;
      if(o>0){
        ok(active.length===1,"active term required");
        const [j,q]=active[0];
        const h=rank[j]<=k?c.find(u=>rank[u]===k):((1<<N)-1)^c.find(u=>rank[u]===m);
        ok(F.includes(h)&&o<=q&&q<=cap(h),"injection");
        use.set(h,(use.get(h)||0)+1);ok(use.get(h)<=2,"multiplicity");report.injections++;
      }
      report.chainChecks++;
    }
    const O=Math.max(0,-sigma*A),old=C(N,k)*Math.min(2*a,Math.max(0,2*(a+b+w.slice(m+2).reduce((x,y)=>x+y,0))-T));
    ok(via===A&&O<=op&&op<=weighted&&weighted<=4*a*Fmax,"bound");
    if(weighted<old)report.strictVersus89++;
    if(sharp){ok(O===4*a*Fmax,"sharp");report.sharpVectors++}
    report.integerVectors++;report.directTerms+=all.length;
  }
  function ordered(r,hi,w=[],lo=1){if(w.length===r){integer(w);return;}for(let v=lo;v<=hi;v++)ordered(r,hi,[...w,v],v);}
  for(const [m,hi] of [[3,9],[4,7],[5,5],[6,4]])ordered(2*m,hi);
  let seed=926153;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
  for(let m=3;m<=6;m++)for(let j=0;j<200;j++)integer(Array.from({length:2*m},()=>1+rand(80)).sort((a,b)=>a-b));
  for(let m=3;m<=8;m++)for(const a of [1,2,7,31])integer([...Array(2*m-1).fill(a),3*a],true);
  function prime(p){if(p<2)return false;if(p%2===0)return p===2;for(let i=3;i*i<=p;i+=2)if(p%i===0)return false;return true;}
  function nextPrime(p){while(!prime(p))p++;return p;}
  const ps=[];for(let p=2;p<=2000;p++)if(prime(p))ps.push(p);
  function physical(p,near=false){
    const m=p.length/2,N=2*m-2,k=m-2,sigma=(-1)**(m-1),a=BigInt(p[0]),b=BigInt(p[1]),{mid}=lattice(N),d=products(p),s=products(p.slice(2)),t=d[d.length-1],Fmax=C(N-1,k-1),B=C(N,k);
    let ex=Array(p.length).fill(0);
    for(let j=0;j<d.length;j++)if(d[j]**2n<t){const sign=(-1)**pop(j);for(let i=0;i<p.length;i++)ex[i]+=sign*((j>>i&1)?-1:1);}
    let num=1n,den=1n;
    for(let i=0;i<p.length;i++){const e=-sigma*ex[i];if(e>0)num*=BigInt(p[i])**BigInt(e);if(e<0)den*=BigInt(p[i])**BigInt(-e);}
    if(num<den){num=1n;den=1n}
    const F=mid.filter(j=>(a*b*s[j])**2n>t);
    ok(F.length<=Fmax,"physical EKR");let wn=1n,wd=1n;
    for(let i=0;i<F.length;i++){
      for(let j=0;j<i;j++){ok(F[i]&F[j],"physical intersection");report.physicalIntersections++}
      const q=(a*b*s[F[i]])**2n;if(q>=t*a*a)wn*=a*a;else{wn*=q;wd*=t}
    }
    ok(num*wd**2n<=den*wn**2n&&num<=den*a**BigInt(4*Fmax),"physical weighted and sharp");
    let good=0;for(let j=0;j<d.length;j++)if((j&1)&&pop(j)===m-1&&(d[j]*a)**2n<=t)good++;
    ok(good>=B&&num**BigInt(m-1)<=den**BigInt(m-1)*a**BigInt(2*(m-2)*good),"physical sieve witness");
    report.physicalVectors++;report.physicalTerms+=d.length;report.physicalWitnesses+=good;
    if(near){const A=ex.reduce((v,e,i)=>v+e*Math.log(p[i]),0);report.primeExamples.push({m,p0:p[0],ratio:Math.max(0,-sigma*A)/(4*Fmax*Math.log(p[0]))});}
  }
  for(let m=3;m<=6;m++)for(let j=0;j<60;j++){const p=new Set();while(p.size<2*m)p.add(ps[rand(ps.length)]);physical([...p].sort((a,b)=>a-b))}
  for(let m=3;m<=6;m++)for(const y of [100,300,1000]){let p=[],q=y;while(p.length<2*m-1){q=nextPrime(q);p.push(q++);}p.push(nextPrime(y**3));physical(p,true);}
  return report;
}
console.log(JSON.stringify(run(), null, 2));
