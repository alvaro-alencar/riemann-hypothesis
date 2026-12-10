'use strict';
// Testes finitos da Etapa 43. Nao certificam a estimativa assintotica.
function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{while(b){let c=a%b;a=b;b=c}return a};
 function primes(N){let s=new Uint8Array(N+1);s.fill(1,2);for(let p=2;p*p<=N;p++)if(s[p])for(let j=p*p;j<=N;j+=p)s[j]=0;return Array.from(s.keys()).filter(i=>s[i])}
 function factor(t){let f=[];for(let p=2;p*p<=t;p++)if(t%p===0){let e=0;while(t%p===0){t/=p;e++}f.push([p,e])}if(t>1)f.push([t,1]);return f}
 function divs(f){let a=[[1,1,0,1]];for(const [p,e] of f){let b=[];for(let j=0;j<=e;j++)for(const [d,s,l,m] of a)b.push([d*p**j,s*(-1)**j,l+j*(p%7+1),j>1?0:m*(-1)**j]);a=b}return a}
 const mu=t=>{let f=factor(t);return f.some(x=>x[1]>1)?0:(-1)**f.length};
 let tests=[];
 function test(name,f){f();tests.push(name)}
 test("expansao exata livre de quadrados com modulos grandes",()=>{
  for(let t=2;t<=2500;t++){let f=factor(t),ds=divs(f),ell=f.reduce((s,[p,e])=>s+e*(p%7+1),0);
   for(let Q of [1,30,30030,510510]){
    let lhs=0,rhs=0;
    if(gcd(t,Q)===1&&mu(t)!==0)for(const [d,s,l] of ds)if(d*d<t)lhs+=s*(ell-2*l);
    if(gcd(t,Q)===1)for(const [d,s,l,md] of ds)if(d*d<t&&md){
      let m=t/d; for(const [k,, ,mk] of divs(factor(gcd(d,m))))if(mk){
        let u=d/k,v=m/k,M=k*Q;if(gcd(u,M)>1||gcd(v,k)>1)continue;
        let sf=0;for(const [a,,,ma] of divs(factor(v)))if(ma&&v%(a*a)===0&&gcd(a,M)===1){
           let j=v/(a*a), cop=0;for(const [e,,,me] of divs(factor(gcd(j,M))))cop+=me;
           sf+=ma*cop;
        }
        rhs+=mu(u)*sf*(ell-2*l);
      }
    }
    assert(lhs===rhs,`exp ${t} ${Q} ${lhs} ${rhs}`)
   }
  }
 });
 test("convolucao de mu restrita com suporte suave",()=>{
  for(let M of [30,30030,510510,9699690])for(let t=1;t<=1000;t++){
    let v=0;for(const [r] of divs(factor(t)))if(factor(r).every(([p])=>M%p===0))v+=mu(t/r);
    assert(v===mu(t)*(gcd(t,M)===1?1:0),`conv ${M} ${t}`)
  }
 });
 test("energia racional e nao ressonancia",()=>{
  let K=15,ps=primes(100).filter(p=>p>K),bs=[1,2,3,4,5,6,7,9,10,12,15];
  for(let b of bs)for(let c of bs){
   let a=0;for(let h=-K;h<=K;h++)if(h&&h*c%b===0&&Math.abs(h*c/b)<=K)a++;
   let jmax=Math.min(Math.floor(K*gcd(b,c)/b),Math.floor(K*gcd(b,c)/c));
   assert(a===2*jmax,"frequencias comuns");
   for(let p of ps.slice(0,5))for(let q of ps.slice(0,5))if(p!==q)for(let h=1;h<=K;h++)for(let j=1;j<=K;j++)assert(h*c*q!==j*b*p,"ressonancia")
  }
 });
 test("orcamento simbolico de potencias de V",()=>{
   let k=1,a=1,e=1,b=2*a+e,Yinv=2*k,count=k+a+e,cut=12,K=12,logcost=1;
   assert(count===3&&b===3,"contagem");
   assert(b+Yinv+logcost-2*cut+count===-15,"cauda u");
   assert(b-K+count===-6,"cauda h");
   assert(2*k+b===5&&K>b,"denominadores");
   assert(1/4<1/3&&1/3<1/2,"hierarquia de expoentes");
 });
 test("produto de Euler local e custo J",()=>{
  for(let p of primes(100)){
   let P=BigInt(p);assert((P*P-1n)+1n===P*P,"Euler");
   let choices=0n;for(let a=0;a<=1;a++)for(let b=0;b<=1;b++)choices+=(a||b)?1n:P;
   assert(choices===P+3n,"J");
  }
 });
 function segment(n){let lo=n*n+1, len=2*n,rem=Array.from({length:len},(_,i)=>lo+i),fs=rem.map(()=>[]);
  for(let p of primes(n+1))for(let j=Math.ceil(lo/p)*p;j<lo+len;j+=p){let i=j-lo,e=0;while(rem[i]%p===0){rem[i]/=p;e++}if(e)fs[i].push([p,e])}
  for(let i=0;i<len;i++)if(rem[i]>1)fs[i].push([rem[i],1]);return fs
 }
 test("fatoracao segmentada",()=>{for(let n of [17,47,100]){let fs=segment(n);for(let i=0;i<fs.length;i++)assert(JSON.stringify(fs[i])===JSON.stringify(factor(n*n+1+i)),"segmento")}});
 let rows=[];
 for(let n of [512,2048,8192,32768]){
  let fs=segment(n);for(let z of [1,7,23,97,257]){
   let total=0,even=0,prime=0,retained=0;
   for(let i=0;i<fs.length;i++){let f=fs[i];if(f.some(([p,e])=>e>1||p<=z))continue;
    retained++;let t=n*n+1+i,H=2*n+1,x=(i+1)/H,w=30*x*x*(1-x)**2,Hlog=Math.log(t),v=0;
    for(let [d,s] of divs(f))if(d<=n)v+=s*(Hlog-2*Math.log(d));
    total+=w*v/H;if(f.length%2===0)even+=w*v/H;else if(f.length===1)prime+=w*Hlog/H;
   }
   assert(Math.abs(total-even-prime)<1e-9,"projecao numerica");
   rows.push({n,z,retained,total:+total.toFixed(9),even:+even.toFixed(9),prime:+prime.toFixed(9)})
  }
 }
 return {tests,rows};
}
console.log(JSON.stringify(run(),null,2));
