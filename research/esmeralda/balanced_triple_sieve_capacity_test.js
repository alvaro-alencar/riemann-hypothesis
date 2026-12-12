function run(){
 const A=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
 const lcm=(a,b)=>a/gcd(a,b)*b;
 const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
 const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]);
 const div=(x,y)=>F(x[0]*y[1],x[1]*y[0]);
 const neg=x=>[-x[0],x[1]];
 const le=(x,y)=>x[0]*y[1]<=y[0]*x[1];
 const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
 const val=x=>Number(x[0])/Number(x[1]);
 const primes=N=>{const s=new Uint8Array(N+1),a=[];for(let i=2;i<=N;i++)if(!s[i]){a.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)s[j]=1}return a};
 const mobphi=n=>{let m=n,mu=1,phi=n;for(let p=2;p*p<=m;p++)if(m%p===0){phi=phi/p*(p-1);m/=p;mu=-mu;if(m%p===0)mu=0;while(m%p===0)m/=p}if(m>1){mu=-mu;phi=phi/m*(m-1)}return [mu,phi]};
 const sieve=D=>{const mp=Array.from({length:D+1},(_,d)=>d?mobphi(d):[0,1]);let G=F(0);for(let d=1;d<=D;d++)if(mp[d][0])G=add(G,F(1,mp[d][1]));const w=[F(0)];for(let d=1;d<=D;d++){let s=F(0);if(mp[d][0])for(let k=1;k*d<=D;k++)if(mp[k][0]&&gcd(BigInt(k),BigInt(d))===1n)s=add(s,F(1,mp[k][1]));w.push(div(mul(F(mp[d][0]*d,mp[d][1]),s),G));}return {G,w}};
 let weightChecks=0,quadraticChecks=0,intervalChecks=0,coverageChecks=0,geometryChecks=0,majorantChecks=0,roughChecks=0;
 for(let D=1;D<=32;D++){
  const {G,w}=sieve(D);A(eq(w[1],F(1)),"lambda1");let q=F(0);
  for(let i=1;i<=D;i++){A(le(F(-1),w[i])&&le(w[i],F(1)),"weight <=1");weightChecks++;
    for(let j=1;j<=D;j++)q=add(q,mul(mul(w[i],w[j]),F(1,lcm(BigInt(i),BigInt(j)))));}
  A(eq(q,div(F(1),G)),"quadratic main");quadraticChecks++;
  for(const start of [0,57,1023])for(const len of [13,80,211]){
   let rough=0,exact=F(0),bylcm=F(0);
   const ps=primes(D);
   for(let t=start+1;t<=start+len;t++){let u=F(0);for(let i=1;i<=D;i++)if(t%i===0)u=add(u,w[i]);if(ps.every(p=>t%p)){rough++;A(eq(u,F(1)),"rough unit");roughChecks++}exact=add(exact,mul(u,u));}
   for(let i=1;i<=D;i++)for(let j=1;j<=D;j++){const m=Number(lcm(BigInt(i),BigInt(j)));bylcm=add(bylcm,mul(mul(w[i],w[j]),F(Math.floor((start+len)/m)-Math.floor(start/m))));}
   A(eq(exact,bylcm),"lcm expansion");A(le(F(rough),exact)&&le(exact,add(div(F(len),G),F(D*D))),"interval bound");intervalChecks++;
  }
 }
 const c=F(47,75),b=F(53,75),delta=F(1,25),one=F(1);
 const f=x=>div(one,mul(x,add(one,neg(x))));
 const width=add(b,neg(c));
 const cert=mul(div(F(2),mul(F(3),delta)),mul(mul(width,width),add(mul(F(1,6),f(c)),mul(F(1,3),f(b)))));
 A(eq(cert,F(47475,191807))&&le(cert,F(1,4))&&!eq(cert,F(1,4)),"strict rational certificate");
 const rows=[];let totalTriples=0,examples=[];
 for(const n of [128,256,512,1024,2048,4096,8192,16384,32768,65536]){
  const X=n*n,H=2*n+1,B=X+H,N=BigInt(n),NB=BigInt(B),n97=N**97n,n47=N**47n,ps=primes(n+1),fac=Array.from({length:H-1},()=>[]),rem=Float64Array.from({length:H-1},(_,i)=>X+i+1);
  for(const p of ps)for(let t=(Math.floor(X/p)+1)*p;t<B;t+=p){const i=t-X-1;while(rem[i]%p===0){fac[i].push(p);rem[i]/=p;}}
  const wn=i=>30n*BigInt(i)**2n*BigInt(H-i)**2n;
  const norm=Number(BigInt(H)**4n);
  let T=0,tw=0,cover=0,sc=0,finite=0;
  const band=ps.filter(p=>BigInt(p)**75n>n47&&BigInt(p)**75n*n97<NB**75n);
  const y=p=>Math.max(0,(Math.log(p)/Math.log(n)-47/75)/(3/25));
  for(let i=0;i<fac.length;i++){
    if(rem[i]>1)fac[i].push(rem[i]);
    const f=fac[i];if(f.length!==3||new Set(f).size!==3)continue;
    const [p,q,r]=f;
    if(BigInt(p*q)**75n<=n97)continue;
    T++;totalTriples++;
    const t=BigInt(X+i+1);A(BigInt(p)*BigInt(q)*BigInt(r)===t,"factorization");
    for(const v of f){A(BigInt(v)**75n*n97<NB**75n,"upper geometry");A(BigInt(v)**75n*NB**75n>n97*n97,"lower geometry");geometryChecks++;}
    const active=f.filter(v=>BigInt(v)**75n>n47),prod=active.reduce((s,v)=>s*BigInt(v),1n);
    A(prod**75n>N**BigInt(47*active.length+9),"exact coverage");coverageChecks++;
    const w=Number(wn(i+1))/norm,yy=f.reduce((s,v)=>s+y(v),0);A(yy>=1-1e-12,"numeric coverage");
    tw+=w;cover+=w*yy;
    if(examples.length<5)examples.push({n,t:Number(t),f});
  }
  for(const p of band){
   // Diagnostic level, deliberately larger than the eventual asymptotic choice /log n.
   const D=Math.max(1,Math.floor(Math.sqrt(H/p))),{G}=sieve(D),small=primes(D);
   let sw=0n;for(let t=(Math.floor(X/p)+1)*p;t<B;t+=p)if(small.every(r=>(t/p)%r!==0))sw+=wn(t-X);
   sc+=y(p)*Number(sw)/norm;
   finite+=y(p)*(H/(p*val(G))+30/16*D*D);
  }
  A(tw<=cover+1e-9&&cover<=sc+1e-9&&sc<=finite+1e-9,"weighted chain");majorantChecks++;
  rows.push({n,triples:T,band:band.length,Tscaled:tw*Math.log(n)/H,coverScaled:cover*Math.log(n)/H,roughScaled:sc*Math.log(n)/H,finiteScaled:finite*Math.log(n)/H});
 }
 return {weightChecks,quadraticChecks,intervalChecks,roughChecks,coverageChecks,geometryChecks,majorantChecks,totalTriples,cert:cert.map(String).join("/"),rows,examples};
}
console.log(JSON.stringify(run(),null,2));
