// Etapa 57: contagem de triplos equilibrados e capacidade negativa.
// Execute: node balanced_triple_capacity_test.js
function run() {
  const maxN=1024, limit=4*maxN*maxN;
  const spf=new Uint32Array(limit+1);
  for(let p=2;p<=limit;p++) if(!spf[p]){
    spf[p]=p;
    if(p*p<=limit) for(let m=p*p;m<=limit;m+=p) if(!spf[m]) spf[m]=p;
  }
  const cuts=[0,1/8,1/4,1/2];
  function admissible(p,n,c){
    if(c===0)return true;
    if(c===1/8)return p>4 || p**8>n;
    if(c===1/4)return p**4>n;
    return p*p>n;
  }
  function f(u){
    if(u===0)return 2;
    if(u<=1/4)return -Math.log1p(-2*u)/(u*(1-u));
    return Math.log((1-2*u)/u)/(u*(1-u));
  }
  function integral(a){
    let sum=0;
    for(const [l,r] of [[a,1/4],[Math.max(a,1/4),1/3]]){
      if(r<=l)continue;
      const steps=20000,h=(r-l)/steps;
      let s=f(l)+f(r);
      for(let j=1;j<steps;j++)s+=(j%2?4:2)*f(l+j*h);
      sum+=h*s/3;
    }
    return sum;
  }
  const integral0=integral(0);
  if(Math.abs(integral0-Math.PI**2/12)>1e-10)throw Error("integral");
  let checked=0;
  const results=[];
  for(const N of [128,256,512,1024]){
    const data=cuts.map(c=>({c,count:0,weighted:0,windowsEnough:0,weightedWindowsEnough:0}));
    let primes=0,weightedPrimes=0;
    for(let n=N;n<2*N;n++){
      let C=0,Cw=0;
      const T=cuts.map(()=>0),Tw=cuts.map(()=>0);
      const X=n*n,H=2*n+1;
      for(let h=1;h<H;h++){
        const t=X+h,p=spf[t],v=h/H,w=30*v*v*(1-v)*(1-v);
        if(p===t){C++;Cw+=w;continue;}
        const rest=t/p,q=spf[rest],r=rest/q;
        if(!(p<q&&q<r&&spf[r]===r))continue;
        let A0=0;
        for(let mask=0;mask<8;mask++){
          let d=1,sign=1;
          for(let i=0;i<3;i++)if(mask&(1<<i)){d*=[p,q,r][i];sign=-sign;}
          if(d*d<t)A0+=sign;
        }
        const balanced=r<p*q;
        if(A0!==(balanced?-2:0))throw Error("A0 "+t);
        checked++;
        if(balanced)cuts.forEach((c,i)=>{if(admissible(p,n,c)){T[i]++;Tw[i]+=w;}});
      }
      primes+=C;weightedPrimes+=Cw;
      data.forEach((a,i)=>{
        a.count+=T[i];a.weighted+=Tw[i];
        if(2*T[i]>=C)a.windowsEnough++;
        if(2*Tw[i]>=Cw)a.weightedWindowsEnough++;
      });
    }
    results.push({N,primes,weightedPrimes,rows:data.map(a=>({...a,ratio:2*a.count/primes,weightedRatio:2*a.weighted/weightedPrimes,macroLimit:2*integral(a.c/2)}))});
  }
  return {checked,integral0,results};
}
console.log(JSON.stringify(run(),null,2));
