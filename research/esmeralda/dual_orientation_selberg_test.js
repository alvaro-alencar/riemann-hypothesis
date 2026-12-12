function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
 const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>F(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],eq=(a,b)=>!lt(a,b)&&!lt(b,a),min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a;
 const z=F(0),one=F(1),half=F(1,2),eps=F(1,10000);
 const levA=u=>min(sub(one,u),sub(half,div(u,F(3))));
 const levB=u=>min(sub(half,div(u,F(4))),mul(F(3,4),sub(one,u)));
 const lev=u=>max(levA(u),levB(u));
 const piece=u=>lt(u,half)?sub(half,div(u,F(4))):lt(u,F(3,5))?mul(F(3,4),sub(one,u)):lt(u,F(3,4))?sub(half,div(u,F(3))):sub(one,u);
 const ex=(u,v)=>[add(half,add(div(u,F(2)),div(v,F(4)))),add(F(1,4),add(div(u,F(2)),mul(F(3,4),v))),add(u,div(v,F(2))),sub(add(u,v),half)];
 let exChecks=0,levelChecks=0;
 for(let i=1;i<1000;i++){
  const b=F(i,1000),l=lev(b);assert(eq(l,piece(b)),"piecewise level");assert(!lt(l,div(sub(one,b),F(2))),"at least BT level");levelChecks+=2;
  const v=mul(F(2),sub(l,eps));if(!lt(z,v))continue;
  const e=lt(levA(b),levB(b))?ex(v,b):ex(b,v);
  for(const x of e){assert(lt(x,one),"strict high frequency exponent");exChecks++;}
  const k=div(min(F(1,1000),min(div(b,F(2)),sub(one,b))),F(10));
  for(const m of [div(b,F(2)),sub(sub(one,k),b)]){
   assert(lt(mul(F(2),k),m),"low frequency geometric margin");exChecks++;
  }
 }
 const ceilScaled=(a,s)=> (a[0]*s+a[1]-1n)/a[1], scale=1000000000n;
 function upper(a,b,N){
  const h=div(sub(b,a),F(N));let sum=0n;
  for(let j=1;j<=N;j++){let right=add(a,mul(h,F(j)));let l=sub(lev(right),eps);assert(lt(z,l),"positive level");sum+=ceilScaled(div(mul(F(2),h),l),scale);}
  return sum;
 }
 const low=ceilScaled(div(F(4,100),F(99,100)),scale)+upper(F(1,100),F(2,5),256);
 const high=upper(F(3,4),F(9,10),256);
 const tail=upper(F(9,10),F(31,32),256)+2n*scale;
 assert(low<1800000000n,"low constant <1.8");assert(high<1850000000n,"high constant <1.85");assert(tail<4350000000n,"tail constant <4.35");
 const primes=N=>{let c=new Uint8Array(N+1),r=[];for(let i=2;i<=N;i++)if(!c[i]){r.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)c[j]=1}return r};
 function muPhi(i){let x=i,m=1,phi=i;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;m=-m;phi=phi/p*(p-1);if(x%p===0){m=0;while(x%p===0)x/=p;}}if(x>1){m=-m;phi=phi/x*(x-1);}return [m,phi];}
 let diagonals=0,weights=0,expansions=0,majorants=0;
 for(let L=2;L<=10;L++){
  let G=z;for(let i=1;i<=L;i++){const [m,phi]=muPhi(i);if(m)G=add(G,F(1,phi));}
  const lam=[z];for(let i=1;i<=L;i++){let v=z;for(let k=1;k*i<=L;k++){let [m,phi]=muPhi(i*k);v=add(v,F(muPhi(k)[0]*m,phi));}lam.push(div(mul(F(i),v),G));assert(!lt(one,lam[i])&&!lt(lam[i],F(-1)),"bounded sieve weights");weights++;}
  assert(eq(lam[1],one),"lambda 1");
  const al=new Map();for(let i=1;i<=L;i++)for(let j=1;j<=L;j++){let d=i*j/Number(gcd(BigInt(i),BigInt(j)));al.set(d,add(al.get(d)||z,mul(lam[i],lam[j])));}
  let diag=z;for(const [d,v] of al)diag=add(diag,div(v,F(d)));assert(eq(diag,div(one,G)),"sieve diagonal");diagonals++;
  for(const n of [32,64,128])for(const p of primes(n).filter(p=>p>Math.sqrt(n)&&p<=n)){
   const X=n*n,H=2*n+1,wn=t=>30n*BigInt(t-X)**2n*BigInt(X+H-t)**2n;
   let direct=z,expanded=z;
   for(let t=(Math.floor(X/p)+1)*p;t<X+H;t+=p){const m=t/p;let s=z;for(let i=1;i<=L;i++)if(m%i===0)s=add(s,lam[i]);
    if(!primes(L).some(q=>m%q===0)){assert(eq(s,one),"rough majorant");majorants++;}
    direct=add(direct,mul(F(wn(t)),mul(s,s)));
   }
   for(const [d,v] of al){let w=0n;for(let t=(Math.floor(X/(p*d))+1)*p*d;t<X+H;t+=p*d)w+=wn(t);expanded=add(expanded,mul(F(w),v));}
   assert(eq(direct,expanded),"exact local expansion");expansions++;
  }
 }
 let factorChecks=0;const table=[];
 for(const n of [128,512,2048,8192,32768,65536]){
  const X=n*n,H=2*n+1,ps=primes(n),res=Array.from({length:H-1},(_,i)=>X+i+1),facs=Array.from({length:H-1},()=>[]);
  for(const p of ps)for(let t=(Math.floor(X/p)+1)*p;t<X+H;t+=p){let i=t-X-1;while(res[i]%p===0){res[i]/=p;facs[i].push(p)}}
  const counts=[0,0,0,0],sums=[0,0,0,0];for(let i=0;i<H-1;i++){if(res[i]>1)facs[i].push(res[i]);const f=facs[i];assert(f.reduce((a,b)=>a*b,1)===X+i+1,"factor reconstruct");factorChecks++;if(f.length!==2||f[0]===f[1])continue;
   const u=Math.log(f[0])/Math.log(n),j=u<=.4?0:u>=.75&&u<=.9?1:u>.9?2:3;
   const t=(i+1)/H,w=30*t*t*(1-t)*(1-t);counts[j]++;sums[j]+=w*2*Math.log(f[0])/H;
  }table.push({n,counts,sums});
 }
 return {levelChecks,exChecks,diagonals,weights,expansions,majorants,factorChecks,low:low.toString(),high:high.toString(),tail:tail.toString(),table};
}
console.log(JSON.stringify(run(),null,2));
