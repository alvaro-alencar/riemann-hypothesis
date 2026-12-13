function run(){
  const assert=(b,s)=>{if(!b)throw Error(s)};
  const abs=x=>x<0n?-x:x;
  const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
  const lcm=(a,b)=>a/gcd(a,b)*b;
  const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);assert(d!==0n,"denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
  const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
  const neg=a=>[-a[0],a[1]];
  const sub=(a,b)=>add(a,neg(b));
  const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
  const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
  const pow=(a,k)=>k<0?Q(a[1]**BigInt(-k),a[0]**BigInt(-k)):Q(a[0]**BigInt(k),a[1]**BigInt(k));
  const cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x>0n?1:x<0n?-1:0};
  const eq=(a,b)=>cmp(a,b)===0;
  const min=(a,b)=>cmp(a,b)<0?a:b;
  const positive=a=>cmp(a,Q(0))>0?a:Q(0);
  const sum=arr=>arr.reduce(add,Q(0));
  const M=1200000, sieve=new Uint8Array(M+1).fill(1);sieve[0]=sieve[1]=0;
  for(let p=2;p*p<=M;p++)if(sieve[p])for(let x=p*p;x<=M;x+=p)sieve[x]=0;
  const weight=p=>BigInt(p.toString(2).length);
  let residueChecks=0,modulusChecks=0,weightChecks=0,repairChecks=0,tentChecks=0,atomChecks=0,quarticChecks=0,energyChecks=0,removedPrimes=0,restoredPrimes=0;
  const rows=[];
  function energy(atoms,h){
    const ev=new Map();let tv=0n;
    for(const [t,d] of atoms){tv+=abs(d);ev.set(t-h,(ev.get(t-h)||0n)+d);ev.set(t,(ev.get(t)||0n)-d)}
    let cur=0n,e=0n,last=null;for(const t of [...ev.keys()].sort((a,b)=>a-b)){if(last!==null)e+=BigInt(t-last)*cur*cur;cur+=ev.get(t);last=t}
    assert(cur===0n,"event sum");assert(e<=BigInt(h)*tv*tv,"L2 moving window bound");energyChecks++;
  }
  function tent(n,atoms,expectZero){
    const X=BigInt(n)**2n,Y=BigInt(n+1)**2n,l=Q(1n,Y),r=Q(1n,X),u=mul(add(l,r),Q(1,2));
    const F=x=>sum(atoms.map(([t,b])=>mul(Q(b),positive(sub(x,Q(1,t))))));
    const delta=add(sub(F(l),mul(Q(2),F(u))),F(r));
    const expected=sum(atoms.map(([t,b])=>mul(Q(b),positive(min(sub(Q(1,t),l),sub(r,Q(1,t)))))));
    assert(eq(delta,expected),"reciprocal tent identity");if(expectZero)assert(eq(expected,Q(0)),"empty weighted gap");
    assert(eq(div(pow(u,2),mul(l,r)),Q((X+Y)**2n,4n*X*Y)),"exact baseline ratio");tentChecks++;
    const c=Q(37),slope=Q(-11,3),aff=x=>add(c,mul(slope,x));
    assert(eq(add(sub(add(F(l),aff(l)),mul(Q(2),add(F(u),aff(u)))),add(F(r),aff(r))),delta),"affine invariance");tentChecks++;
  }
  function quartic(n){
    const X=BigInt(n)**2n,Y=BigInt(n+1)**2n,H=Y-X, l=Q(1,Y),r=Q(1,X);
    const cs=[X*X*Y*Y,-2n*X*Y*(X+Y),X*X+4n*X*Y+Y*Y,-2n*(X+Y),1n].map(a=>Q(30n*a,H**4n));
    const g=u=>sum(cs.map((a,k)=>mul(a,pow(u,-k))));
    const rawW=t=>cmp(Q(t),Q(X))<=0||cmp(Q(t),Q(Y))>=0?Q(0):Q(30n*(BigInt(t)-X)**2n*(Y-BigInt(t))**2n,H**4n);
    const intG=sum(cs.map((a,k)=>mul(a,Q(Y**BigInt(k+1)-X**BigInt(k+1),BigInt(k+1)))));
    assert(eq(intG,Q(H)),"quartic integral");quarticChecks++;
    for(let t=Number(X)-2;t<=Number(Y)+2;t++){
      const a=Q(1,t),lo=cmp(a,l)>0?a:l;
      let integral=Q(0);
      if(cmp(lo,r)<0){
        const primitive=u=>sum(cs.slice(1).map((c,i)=>{const k=i+1;return mul(c,add(mul(Q(-(k+1)),pow(u,-k)),mul(mul(Q(k),a),pow(u,-k-1))))}));
        integral=sub(primitive(r),primitive(lo));
      }
      assert(eq(integral,rawW(t)),"quartic atom identity");if(cmp(a,l)>=0&&cmp(a,r)<=0)assert(eq(g(a),rawW(t)),"reciprocal kernel");atomChecks++;
    }
    assert(eq(g(l),Q(0))&&eq(g(r),Q(0)),"zero endpoints");quarticChecks++;
  }
  const combined=[];
  for(const [n,k] of [[16,2],[32,3],[64,4],[128,4],[256,5],[512,5]]){
    const X=n*n,Y=(n+1)*(n+1),m=Number(Array.from({length:k},(_,i)=>BigInt(i+1)).reduce(lcm,1n)),rem=new Map(),repair=new Map(),deleted=[],added=[];
    for(let p=X+1;p<Y;p++)if(sieve[p]){
      const r=p%m,w=weight(p);assert(gcd(BigInt(r),BigInt(m))===1n,"unit removed");
      rem.set(r,(rem.get(r)||0n)+w);deleted.push([p,w]);removedPrimes++;
    }
    let end=Y;const enough=()=>[...rem].every(([r,v])=>(repair.get(r)||0n)>=v);
    while(!enough()){
      end++;assert(end<4*X&&end<M,"finite repair disjoint");
      if(sieve[end]&&rem.has(end%m)){const w=weight(end);repair.set(end%m,(repair.get(end%m)||0n)+w);added.push([end,w,end%m]);}
    }
    const D=[...rem.keys()].reduce((d,r)=>lcm(d,repair.get(r)),1n),atoms=deleted.map(([t,w])=>[t,-w*D]);
    for(const [t,w,r] of added){const plus=w*rem.get(r)*(D/repair.get(r));assert(plus>=0n&&plus<=w*D,"repair weight in [1,2]");weightChecks++;atoms.push([t,plus]);restoredPrimes++;}
    assert(enough(),"finite supply");repairChecks++;
    for(let q=1;q<=k;q++){
      assert(m%q===0,"divisibility");modulusChecks++;
      let bucket=Array(q).fill(0n);for(const [t,d] of atoms)bucket[t%q]+=d;
      for(const b of bucket){assert(b===0n,"exact residue conservation");residueChecks++;}
      for(const h of [1,2,5,11,31,n]){
        energy(atoms,h);energy(atoms.map(([t,d])=>[t,t%q===0?-d:d]),h);
      }
    }
    const modified=[];
    for(let p=X-2;p<=end+2;p++)if(sieve[p]){
      const d=atoms.find(([t])=>t===p)?.[1]||0n, b=weight(p)*D+d;
      assert(b>=0n&&b<=2n*weight(p)*D,"bounded prime-supported weight");if(X<p&&p<Y)assert(b===0n,"gap prime deleted");weightChecks++;modified.push([p,b]);
    }
    tent(n,modified,true);tent(n,deleted.map(([t,w])=>[t,w]),false);
    quartic(n);
    const mass=deleted.reduce((s,[,w])=>s+w,0n);
    assert(atoms.reduce((s,[,d])=>s+abs(d),0n)===2n*D*mass,"exact TV");repairChecks++;
    combined.push({D,atoms});rows.push({n,k,m,deleted:deleted.length,repairPrimes:added.length,repairLength:end-Y,deletedMass:mass.toString()});
  }
  const Dall=combined.reduce((s,v)=>lcm(s,v.D),1n),all=combined.flatMap(v=>v.atoms.map(([t,d])=>[t,d*(Dall/v.D)]));
  for(const h of [1,5,37,113,1000,10000,50000])energy(all,h);
  for(const n of [17,33,65]){const X=n*n,Y=(n+1)*(n+1),atoms=[];for(let t=X-4;t<=Y+4;t++)if(sieve[t])atoms.push([t,weight(t)]);tent(n,atoms,false);quartic(n)}
  const numerical=[];
  for(const n of [16,64,256,1024,4096]){
    const X=n*n,Y=(n+1)**2,H=Y-X, steps=12000;
    const wp=v=>60*v*(1-v)*(1-2*v),wpp=v=>60*(1-6*v+6*v*v);
    let I=0;for(let j=0;j<=steps;j++){let v=j/steps,t=X+H*v;I+=(j===0||j===steps?1:j%2?4:2)*Math.abs(2*t*wp(v)+t*t/H*wpp(v))}
    I/=3*steps;const D=Math.log1p(H*H/(4*X*Y)),threshold=H/I*n*n;
    numerical.push({n,n2D:n*n*D,n2QuarticThreshold:threshold});
  }
  return {residueChecks,modulusChecks,weightChecks,repairChecks,tentChecks,atomChecks,quarticChecks,energyChecks,removedPrimes,restoredPrimes,rows,numerical};
}
console.log(JSON.stringify(run(),null,2));
