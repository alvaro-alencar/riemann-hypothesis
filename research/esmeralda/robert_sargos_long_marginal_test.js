function run(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const configs=[{a:59,b:60,c:59,d:60,lo:118,hi:119},{a:735,b:750,c:495,d:510,lo:1230,hi:1240}].map((x,i)=>({...x,den:i?1000:100}));
 function primes(N){const v=new Uint8Array(N+1),ps=[];for(let p=2;p<=N;p++)if(!v[p]){ps.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)v[j]=1}return ps}
 const inband=(p,n,a,b,den)=>{const z=BigInt(p)**BigInt(den);return z>=BigInt(n)**BigInt(a)&&z<=BigInt(n)**BigInt(b)};
 function window(n,ps){const X=n*n,H=2*n+1,rem=Array.from({length:H-1},(_,i)=>X+i+1),fs=Array.from({length:H-1},()=>[]),sf=new Uint8Array(H-1).fill(1);
 for(const p of ps)for(let t=(Math.floor(X/p)+1)*p;t<X+H;t+=p){let i=t-X-1,k=0;while(rem[i]%p===0){rem[i]/=p;k++}if(k)fs[i].push(p);if(k>1)sf[i]=0}
 for(let i=0;i<rem.length;i++)if(rem[i]>1)fs[i].push(rem[i]);return {X,H,fs,sf}}
 let incidenceChecks=0,weightedChecks=0,repetitionChecks=0,geometryChecks=0,expoChecks=0,cutChecks=0;
 let table=[];
 for(const n of [1024,4096,16384,65536,262144]){
  const ps=primes(n+1),{X,H,fs,sf}=window(n,ps);
  const W=t=>30n*BigInt(t-X)**2n*BigInt(X+H-t)**2n;
  for(let ci=0;ci<configs.length;ci++){
   const {a,b,c,d,lo,hi,den}=configs[ci],P=ps.filter(p=>inband(p,n,a,b,den)),R=ps.filter(q=>inband(q,n,c,d,den)),sP=new Set(P),sR=new Set(R),L=BigInt(n)**BigInt(lo),B=BigInt(n)**BigInt(hi);
   const good=z=>{let v=BigInt(z)**BigInt(den);return v>=L&&v<=B};
   const direct=new Map(),byPair=new Map();
   let triples=0,example=null;
   function put(M,t,p,q){const key=t+":"+p+":"+q;M.set(key,[t,p,q])}
   for(let i=0;i<fs.length;i++)if(sf[i]){let t=X+i+1;for(const p of fs[i])if(sP.has(p))for(const q of fs[i])if(sR.has(q)&&p!==q&&good(p*q)){put(direct,t,p,q);if(fs[i].length===3){triples++;if(!example)example=[t,p,q,t/(p*q)];if(ci===1){assert(p*q===t/fs[i].find(j=>j!==p&&j!==q),"cofactor");assert(p*q>n**1.16,"new geometry");geometryChecks++}}}}
   for(const p of P)for(const q of R)if(good(p*q)){if(p===q){for(let t=(Math.floor(X/(p*q))+1)*p*q;t<X+H;t+=p*q){assert(!sf[t-X-1],"repeat");repetitionChecks++}continue}for(let t=(Math.floor(X/(p*q))+1)*p*q;t<X+H;t+=p*q)if(sf[t-X-1])put(byPair,t,p,q)}
   assert(direct.size===byPair.size,"size");incidenceChecks++;
   for(const k of direct.keys()){assert(byPair.has(k),"key");incidenceChecks++}
   for(const Q of [1,6,30,101])for(const signed of [false,true]){
    const sum=M=>{let s=0n;for(const [t,p,q] of M.values())if(gcd(t,Q)===1)s+=W(t)*BigInt(signed?((p%5)-2)*((q%7)-3):1);return s};
    assert(sum(direct)===sum(byPair),"weighted");weightedChecks++;
   }
   let main=0;for(const p of P)for(const q of R)if(p!==q&&good(p*q))main+=6/Math.PI**2/((p+1)*(q+1));
   let total=0n;for(const [t] of direct.values())total+=W(t);
   table.push({n,ci,P:P.length,R:R.length,inc:direct.size,tripleInc:triples,example,actual:Number(total)/Number(BigInt(H)**5n),main});
  }
 }
 // Verify product-interval ramps exactly at all integer points, including empty/one-point cuts.
 for(const D of [10,100,1000])for(const [l,r] of [[D,D],[D+1,2*D],[2*D,4*D-1],[4*D,4*D]]){
   const a=Math.log((l-.5)/D),b=Math.log(l/D),c=Math.log(r/D),d=Math.log((r+.5)/D);
   for(let z=D;z<=4*D;z++){let y=Math.log(z/D),v=y<a||y>d?0:y<b?(y-a)/(b-a):y<=c?1:(d-y)/(d-c);assert(v===(z>=l&&z<=r?1:0),"ramp");cutChecks++}
 }
 // exact units 1/4000000; 4*exponents in units 1/1000.
 for(const [p,r,d] of [[590,590,1190],[735,495,1240]]){
   const four=[2*d+2000-r,3*d+1000-p,4*d-2*r,4*d-2000];
   for(const f of four){assert(f<=3985,"raw exponent");assert(f*1000+2*40+1600+1000<4000000-10,"with loss and log allowance");expoChecks++}
 }
 return {incidenceChecks,weightedChecks,repetitionChecks,geometryChecks,cutChecks,expoChecks,table};
}
console.log(JSON.stringify(run(),null,2));
