// Exact finite checks; not a proof of an asymptotic estimate.
function run(){
  const assert=(x,m)=>{if(!x)throw Error(m)};
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const fact=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
  const pop=m=>{let k=0;while(m){m&=m-1;k++}return k};
  let configs=0,energyPairs=0,supportCases=0,momentCases=0;
  for(const ps of [[2,3,5,7,11,13],[17,19,23,29,31,37],[41,43,47,53,59,61,67,71],[2,3,5,7,11,13,17,19]]){
    const P=ps.reduce((s,p)=>s*BigInt(p),1n);
    const N=1<<ps.length,ds=Array.from({length:N},(_,m)=>ps.reduce((s,p,i)=>m&(1<<i)?s*BigInt(p):s,1n));
    const M=ps.reduce((s,p)=>s+P/BigInt(p),0n);
    for(const k of [0,2,4,6,8]){
      let eps=0n;for(let m=0;m<N;m++)if(pop(m)===k+1)eps+=P/ds[m];
      assert(eps*fact(k+1)*P**BigInt(k)<=M**BigInt(k+1),"factorial epsilon");
      const coeff=Array(N).fill(0n);let direct=0n,absTail=0n,rowTail=0n;
      for(let a=0;a<N;a++)if(pop(a)>k){
        for(let d=a;;d=(d-1)&a){coeff[d]+=(pop(a)%2?-1n:1n)*P/ds[a];if(d===0)break;}
        for(let b=0;b<N;b++){
          const sigma=ps.reduce((s,p,i)=>(a&b)&(1<<i)?s*BigInt(p+1):s,1n);
          const term=(P/ds[a])*(P/ds[b])*sigma;rowTail+=term;
          if(pop(b)>k){absTail+=term;direct+=(pop(a)+pop(b))%2?-term:term;}
          energyPairs++;
        }
      }
      const energy=coeff.reduce((s,v,d)=>s+ds[d]*v*v,0n);
      assert(energy===direct&&energy<=absTail&&absTail<=rowTail,"tail energy");
      const q=ps.map(p=>BigInt(p));
      const rowBase=q.reduce((s,p)=>s*(p*p+p),1n);
      // exact rowTail/P² = product(1+1/p) * sum_{|a|>k} product R_p,
      // R_p=(2p+1)/(p(p+1)) <= 3/p.
      let rhs=0n;for(let a=0;a<N;a++)if(pop(a)>k)rhs+=q.reduce((s,p,i)=>s*(a&(1<<i)?2n*p+1n:p*p+p),1n);
      assert(rowTail===rhs,"row factorization");
      for(const p of q)assert((2n*p+1n)*p<=3n*p*(p+1n),"row weight");
      configs++;momentCases++;
    }
  }
  for(let K=1;K<=100;K++)for(let J=0;J<=10;J++){
    const scale=2n**BigInt(J);let sum=0n;
    for(let j=0;j<=J;j++)sum+=BigInt(2*(K+j)+1)*2n**BigInt(J-j);
    assert(sum<=BigInt(4*K+6)*scale,"support");
    supportCases++;
  }
  // exponent arithmetic on denominator 400
  const d=400,D=10,B=25,l=25;
  const countLow=d-l, countHigh=d-B, countOsc=d/2+(B+l)/2+l+D+B;
  const countWorst=Math.max(countLow,countHigh,countOsc)+2*D;
  const signedLow=d-2*l+2*D,signedHigh=d+D-B;
  const phase=Math.max(d/2+(B+l)/2,d/2+D);
  const off=phase+2*l+4*D+2*B;
  assert(countWorst===395&&countWorst<d,"physical double sum");
  assert(signedLow===370&&signedHigh===385&&off===365&&off<d,"spectral budgets");
  return {configs,momentCases,energyPairs,supportCases,exponents:{countWorst:"79/80",signedLow:"37/40",signedHigh:"77/80",offDiagonal:"73/80"},groups:3};
}
console.log(JSON.stringify(run(),null,2));
