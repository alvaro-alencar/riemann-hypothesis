// Finite exact checks only, not a certification of the asymptotic proof.
function run(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 const pop=n=>{let k=0;while(n){k+=n&1;n>>=1}return k};
 const ps=[2,3,5,7,11,13,17], subsets=(p)=>Array.from({length:1<<p.length},(_,i)=>({d:p.reduce((s,q,j)=>i&(1<<j)?s*q:s,1),k:pop(i),mu:pop(i)%2?-1:1}));
 const choose=(m,k)=>{if(k>m)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(m-i+1)/BigInt(i);return x};
 let bonferroni=0,energy=0,frequencies=0,counts=0,pairs=0;
 for(let m=0;m<=15;m++)for(let K=0;K<=m+2;K++){
  let s=0n;for(let j=0;j<=K;j++)s+=(j%2?-1n:1n)*choose(m,j);
  const indicator=m===0?1n:0n,abs=x=>x<0n?-x:x;
  assert(abs(s-indicator)<=choose(m,K+1),"Bonferroni");
  if(K%2===0)assert(s>=indicator,"upper truncation");
  bonferroni++;
 }
 for(let size=1;size<=ps.length;size++){
  const p=ps.slice(0,size),E=p.reduce((s,q)=>s*q,1),D=BigInt(E),es=subsets(p);
  const C=(K)=>new Map(es.map(({d})=>[d,es.filter(e=>e.k<=K&&e.d%d===0).reduce((s,e)=>s+BigInt(e.mu)*D/BigInt(e.d),0n)]));
  const norm=m=>[...m].reduce((s,[d,c])=>s+BigInt(d)*c*c,0n);
  const full=C(size);
  assert(norm(full)===p.reduce((s,q)=>s*BigInt(q*q-q+1),1n),"full energy");
  for(let K=0;K<=size;K++){
   const cut=C(K),tail=new Map([...full].map(([d,c])=>[d,c-cut.get(d)]));
   let major=0n,tilted=0n;
   for(const e of es)for(const f of es){
    const g=gcd(e.d,f.d), sigma=p.filter(q=>g%q===0).reduce((s,q)=>s*BigInt(q+1),1n),term=D/BigInt(e.d)*(D/BigInt(f.d))*sigma;
    if(e.k>K&&f.k>K)major+=term;
    tilted+=(2n**BigInt(e.k))*term;
   }
   assert(norm(tail)<=major,"tail energy absolute");
   assert(major*(2n**BigInt(K+1))<=tilted,"Rankin energy");
   assert(tilted===p.reduce((s,q)=>s*BigInt(q*q+5*q+2),1n),"tilted product");
   let deltaTail=es.filter(e=>e.k>K).reduce((s,e)=>s+D/BigInt(e.d),0n);
   assert(deltaTail*(2n**BigInt(K+1))<=p.reduce((s,q)=>s*BigInt(q+2),1n),"reciprocal tail");
   energy++;
   if(size<=4){
    const modes=new Map();for(const e of es.filter(e=>e.k<=K))for(let h=1;h<=e.d;h++){const g=gcd(h,e.d),key=`${h/g}/${e.d/g}`;modes.set(key,(modes.get(key)||0n)+BigInt(e.mu)*D/BigInt(e.d))}
    for(const [r,c] of modes){assert(c===cut.get(Number(r.split("/")[1])),"common cutoff");frequencies++}
   }
  }
 }
 for(const size of [2,4,6])for(const K of [0,2,4,6]){
  const es=subsets(ps.slice(0,size)),N=3333;
  let direct=0,upper=0;
  for(let m=1;m<=N;m++){if(ps.slice(0,size).every(p=>m%p))direct++;upper+=es.filter(e=>e.k<=K&&m%e.d===0).reduce((s,e)=>s+e.mu,0)}
  assert(upper===es.filter(e=>e.k<=K).reduce((s,e)=>s+e.mu*Math.floor(N/e.d),0)&&upper>=direct,"density count");counts++;
 }
 const mu=m=>{let s=1;for(let p=2;p*p<=m;p++)if(m%p===0){m/=p;s=-s;if(m%p===0)return 0;}return m>1?-s:s};
 for(let t=2;t<=5000;t++){
  const rough=m=>[2,3,5].every(p=>m%p);
  if(!rough(t)||!mu(t))continue;
  let a=0,b=0;for(let d=1;d*d<t;d++)if(t%d===0){const weight=t/d-d;a+=mu(d)*weight;b+=mu(d)*Number(rough(d))*Number(rough(t/d))*weight}
  assert(a===b,"squarefree rough factorization");pairs++;
 }
 // exponent bounds with denominator 6000
 const den=6000,d=6,a=200,h=30;
 assert(den-2*a+2*d<den && den-h+d<den,"tails");
 assert(den/2+(a+h)/2+2*a+2*(2*d+h)<den*0.61,"correlation budget");
 assert(den/2+d+2*a+2*(2*d+h)<den*0.61,"second derivative budget");
 return {groups:5,bonferroni,energy,frequencies,counts,pairs};
}
console.log(JSON.stringify(run(),null,2));
