// Esmeralda 147: exact regression of two-anchor separated sieve.
function run(){
  const check=(x)=>{if(!x)throw Error("assertion");};
  const limit=400000,spf=new Int32Array(limit+1);
  for(let p=2;p<=limit;p++)if(!spf[p])for(let t=p;t<=limit;t+=p)if(!spf[t])spf[t]=p;
  function fac(t){let f=[];while(t>1){let p=spf[t],e=0;while(t%p===0){t/=p;e++;}f.push([p,e]);}return f;}
  function gcd(a,b){while(b){let r=a%b;a=b;b=r;}return a;}
  function mul(x,y){let a=x[0]*y[0],b=x[1]*y[1],g=gcd(a,b);return [a/g,b/g];}
  function subsets(ps){let s=[[1n,1]];for(let p of ps)s=s.concat(s.map(([d,k])=>[d*BigInt(p),-k]));return s;}
  let cases=0,quartets=0,bandChecks=0,gapCases=0,floorChecks=0,sieveChecks=0,residueChecks=0;
  for(let t=2;t<=limit;t++){
    let f=fac(t);if(f.length<4||f.length%2||f.some(x=>x[1]!==1))continue;
    const ps=f.map(x=>x[0]),T=BigInt(t),n=BigInt(Math.floor(Math.sqrt(t))),N=n+1n,p=BigInt(ps[0]),q=BigInt(ps[1]),d=p*q;
    let direct=[1n,1n],signed=[1n,1n],positive=[1n,1n];
    for(const [h,k] of subsets(ps))if(h*h<T)direct=mul(direct,k===1?[T,h*h]:[h*h,T]);
    for(const [u,k] of subsets(ps.slice(2))){
      const v=T/d/u,lo=u<v?u:v,hi=u>v?u:v;
      let x=[1n,1n];if(d*lo>hi)x=d*lo>p*p*hi?[p*p,1n]:[d*lo,hi];
      signed=mul(signed,k===1?x:[x[1],x[0]]);positive=mul(positive,x);quartets++;
      for(const s of [1n,2n,p,p*p-1n])if(s>=1n&&s<p*p){
        const live=d*u>s*v&&d*v>s*u;
        check(live===(x[0]>s*x[1]));
        if(live)check(d*d*u*u>n*n*s&&u*u*s<N*N);
        bandChecks++;
      }
    }
    check(direct[0]*signed[1]===direct[1]*signed[0]);
    let abs=direct[0]>=direct[1]?direct:[direct[1],direct[0]];
    check(abs[0]*positive[1]<=abs[1]*positive[0]);cases++;
    if(ps[1]<=7&&ps[2]>11)gapCases++;
  }
  for(let n=30;n<=150;n+=5)for(const d of [6,10,15,21])for(const s of [1,2,3])for(const l1 of [1,2,3,5])for(const l2 of [1,2,3,5]){
    let X=n*n,B=(n+1)*(n+1),A=X+Math.floor((B-X)/3),Y=B-1;
    let inBand=u=>d*d*u*u>n*n*s&&u*u*s<B;
    let a=0,b=0;
    for(let u=l1;u<=n+1;u+=l1)if(inBand(u))a+=Math.floor(Y/(d*u*l2))-Math.floor(A/(d*u*l2));
    for(let t=A+1;t<=Y;t++)if(t%d===0){let h=t/d;for(let u=1;u<=n+1&&u<=h;u++)if(h%u===0&&u%l1===0&&(h/u)%l2===0&&inBand(u))b++;}
    check(a===b);floorChecks++;
  }
  const mu=r=>{let f=fac(r);return f.some(x=>x[1]>1)?0:(f.length%2?-1:1);};
  const phi=r=>{let a=r;for(const [p] of fac(r))a=a/p*(p-1);return a;};
  const lcm=(a,b)=>a/gcd(a,b)*b;
  for(const D of [2,3,5,7,10,12]){
    let M=1n,P=1n;for(let r=1;r<=D;r++){M=lcm(M,BigInt(phi(r)));P=lcm(P,BigInt(r));}
    let G=0n;for(let r=1;r<=D;r++)if(mu(r))G+=M/BigInt(phi(r));
    let w=Array(D+1).fill(0n);
    for(let i=1;i<=D;i++){for(let r=i;r<=D;r+=i)w[i]+=BigInt(i*mu(r/i)*mu(r))*M/BigInt(phi(r));check(w[i]<=G&&w[i]>=-G);}
    check(w[1]===G);
    let sum=0n;for(let u=1n;u<=P;u++){let a=0n;for(let i=1;i<=D;i++)if(u%BigInt(i)===0n)a+=w[i];sum+=a*a;residueChecks++;}
    check(sum===P*M*G);sieveChecks++;
  }
  return {limit,cases,quartets,bandChecks,gapCases,floorChecks,sieveChecks,residueChecks};
}
console.log(JSON.stringify(run()));
