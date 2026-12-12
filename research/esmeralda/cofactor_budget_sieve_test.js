function run(){
 const assert=(b,s)=>{if(!b)throw Error(s)},gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a},gcdB=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 const Dlevel=(N,d,q)=>{let l=0n,h=q+1n;while(h-l>1n){let k=(l+h)/2n;if(d*k**3n<=N)l=k;else h=k}return l};
 let seed=92417;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 let levels=0,strict=0,full=0,physical=0,budgets=0,grid=0,half=0,sieveCases=0,sievePoints=0,diagonals=0;
 const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
 function check(N,d,q){const D=Dlevel(N,d,q),old=Dlevel(q,1n,q);assert(d*q<=N&&D>=old&&D<=q&&d*D**3n<=N,"level");assert(D===q||d*(D+1n)**3n>N,"maximal");levels++;strict+=+(D>old);full+=+(D===q);return D}
 for(const N of [100,1000,10000,100000,1000000,100000000])for(let j=0;j<2000;j++){let q=2+rand(Math.min(1000,Math.floor(N/2))-1),d=1+rand(Math.floor(N/q));check(BigInt(N),BigInt(d),BigInt(q))}
 for(let m=2;m<=6;m++)for(let j=0;j<80;j++){const s=new Set();while(s.size<2*m)s.add(ps[rand(ps.length)]);const p=[...s].sort((a,b)=>a-b),t=p.reduce((a,b)=>a*BigInt(b),1n);let l=0n,h=t;while(h-l>1n){const k=(h+l)/2n;if(k*k<=t)l=k;else h=k}const N=l+1n;
   let d=1n;for(let ell=1;ell<m;ell++){d*=BigInt(p[ell-1]);const q=BigInt(p[ell-1]);assert(d*d*q*q<=t,"prefix witness");check(N,d,q);physical++}
 }
 for(const N of [1000,10000,100000])for(const z of [2,3,5,10,20,50,100]){let sum=0,bound=0;for(let d=1;d<=Math.floor(N/z);d++){const R=N/d,D=Number(Dlevel(BigInt(N),BigInt(d),BigInt(Math.floor(R))));sum+=D*D*Math.log(2*R)}for(let P=z;P<=N;P*=2)bound+=N/P*(2*P)**(2/3)*Math.log(4*P);assert(sum<=bound+1e-7,"dyadic budget");budgets++}
 function sieve(D,q,a,h){let mu=[0,1],phi=[0,1];for(let r=2;r<=D;r++){let x=r,s=1,v=r;for(let p=2;p*p<=x;p++)if(x%p===0){let e=0;while(x%p===0){x/=p;e++}v=v/p*(p-1);s=e>1?0:-s}if(x>1){v=v/x*(x-1);s=-s}mu[r]=s;phi[r]=v}
   let L=1n,M=1n;for(let r=1;r<=D;r++){let x=BigInt(phi[r]);L=L/gcdB(L,x)*x;M=M/gcdB(M,BigInt(r))*BigInt(r)}
   let g=0n;for(let r=1;r<=D;r++)if(mu[r])g+=L/BigInt(phi[r]);
   let w=Array(D+1).fill(0n);for(let e=1;e<=D;e++)for(let r=e;r<=D;r+=e)w[e]+=BigInt(e*mu[r/e]*mu[r])*(L/BigInt(phi[r]));
   assert(w[1]===g&&w.every(x=>x>=-g&&x<=g),"weights");
   let diag=0n;for(let i=1;i<=D;i++)for(let j=1;j<=D;j++)diag+=w[i]*w[j]*(M*M/BigInt(i*j/gcd(i,j)));
   assert(diag===M*M*L*g,"exact diagonal");diagonals++;
   let Q=0n,rough=0;for(let v=a+1;v<=a+h;v++){let b=0n;for(let e=1;e<=D;e++)if(v%e===0)b+=w[e];Q+=b*b;if(ps.every(p=>p>q||v%p!==0)){assert(b===g,"rough point");rough++}sievePoints++}
   assert(BigInt(rough)*g*g<=Q&&Q<=BigInt(h)*L*g+BigInt(D*D)*g*g,"exact interval bound");sieveCases++;
 }
 for(let j=0;j<100;j++){let q=ps[rand(11)],d=1+rand(100),N=d*q*(1+rand(500));sieve(Number(Dlevel(BigInt(N),BigInt(d),BigInt(q))),q,100+rand(10000),50+rand(160))}
 for(let L of [30,60,120])for(let q=1;q<=L/2;q++)for(let s=q;s+q<=L;s++){const a=Math.min(2*q,L-s);assert(q<=a&&a<=2*q,"ratio");if(s+2*q<=L){assert(a===2*q,"half ratio");half++}if(s+q<L)assert(a>q,"strict interior");grid++}
 function simpson(f,a,b,N=4000){if(!(b>a))return 0;let s=f(a)+f(b);for(let i=1;i<N;i++)s+=(i%2?4:2)*f(a+(b-a)*i/N);return s*(b-a)/(3*N)}
 const integrals=[];for(let r of [.001,.01,.05,.1,.2,.24,.26,.3]){const end=(1-r)/2,cuts=[r,end,.25,1/3,(1-r)/3].filter(x=>x>=r&&x<=end).sort((a,b)=>a-b);
   const f=v=>{const u=Math.min(v,1-2*v),c=Math.min(u,Math.max(r,1-3*v));return (c-r)/(v*v)+2/v*Math.log((1-c-v)/(1-u-v))};
   let I=0;for(let j=1;j<cuts.length;j++)I+=simpson(f,cuts[j-1],cuts[j]);const J=Math.log(4/(27*r*(1-r)**2)),cube=r<.25?Math.log(.25/r)+4*r-1:0;
   assert(I>=J-1e-8&&I<2*J&&I<=2*J-cube+1e-8,"integral comparison");integrals.push({rho:r,old:24*J,newQuadrature:12*I,formulaBound:12*(2*J-cube)});
 }
 return {levels,strict,full,physical,budgets,grid,half,sieveCases,sievePoints,diagonals,integrals};
}
console.log(JSON.stringify(run(),null,2));
