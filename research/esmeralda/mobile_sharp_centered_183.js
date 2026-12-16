function run(){
  const N=4096, lambda=new Int8Array(N+1),mu=new Int8Array(N+1),spf=new Int32Array(N+1),dv=Array.from({length:N+1},()=>[]);
  const check=(c,m)=>{if(!c)throw Error(m)};
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  for(let p=2;p<=N;p++)if(!spf[p])for(let j=p;j<=N;j+=p)if(!spf[j])spf[j]=p;
  lambda[1]=mu[1]=1;
  for(let d=2;d<=N;d++){let p=spf[d],m=d/p;lambda[d]=-lambda[m];mu[d]=m%p? -mu[m]:0}
  for(let d=1;d<=N;d++)for(let j=d;j<=N;j+=d)dv[j].push(d);
  let convolution=0, floorChecks=0, windows=0, parity=0, budgets=0;
  for(let Q=1;Q<=192;Q++){
    const rad=dv[Q].filter(e=>mu[e]!==0);
    for(let d=1;d<=2048;d++){
      let v=0;for(const b of rad)if(d%b===0)v+=lambda[d/b];
      check(v===(gcd(d,Q)===1?lambda[d]:0),"mobile convolution");convolution++;
    }
    for(let i=0;i<8;i++){
      const X4=4*(64+((Q*37+i*113)%3000))+(i%4),h4=1+((Q*13+i*19)%100),end=X4+h4;
      let s0=0,s1=0,t0=0,t1=0;
      const cut=Math.floor(Math.sqrt(X4/4));
      for(let d=1;d<=cut;d++)if(gcd(d,Q)===1){
        let mcount=0;for(const e of rad)mcount+=mu[e]*(Math.floor(end/(4*e*d))-Math.floor(X4/(4*e*d)));
        let brute=0;for(let m=Math.floor(X4/(4*d))+1;m<=Math.floor(end/(4*d));m++)if(gcd(m,Q)===1)brute++;
        check(mcount===brute,"floor");floorChecks++;
        s0+=lambda[d]*mcount;s1+=lambda[d]*mcount*d;
      }
      for(let t=Math.floor(X4/4)+1;t<=Math.floor(end/4);t++)if(gcd(t,Q)===1){
        for(const d of dv[t])if(d<=cut){t0+=lambda[d];t1+=lambda[d]*d}
        if(Math.floor(Math.sqrt(t))**2!==t){
          const logProxy=new Map();let m=t;while(m>1){const p=spf[m];logProxy.set(p,(p%11)+1);m/=p}
          const weight=v=>{let s=0;while(v>1){let p=spf[v];s+=logProxy.get(p);v/=p}return s};
          let A=0,R=0;
          for(const d of dv[t])if(d*d<t)A+=lambda[d]*(weight(t)-2*weight(d));
          for(let a=1;a*a<=t;a++)if(t%(a*a)===0){let m=t/(a*a);if(m>1){let p=spf[m],v=m;while(v%p===0)v/=p;if(v===1)R+=logProxy.get(p)}}
          check((lambda[t]===-1?A:0)===R,"parity");parity++;
        }
      }
      check(s0===t0&&s1===t1,"window");windows++;
    }
  }
  const S=6000,delta=200,kappa=200,ell=480,U=600,eps=6;
  let minSaving=Infinity;
  for(let d=S-delta;d<=S;d+=10)for(let a=0;a<=delta;a+=10)for(let b=0;b<=kappa;b+=10)for(let beta=-kappa;beta<=delta;beta+=10){
    // All variables are exponents in units 1/6000.
    const Y=d-b-2*a, R=Y/2,F=beta+b+2*a+2*S-2*d;
    const first=(F+ell-R)/2,second=-(F+R)/2;
    const saving=-Math.max(-ell,first,second)/2-2*eps;
    check(Y>=S-3*delta-kappa&&R>=2600&&F>=-200&&F<=1200,"range");
    check(saving>delta,"type II");minSaving=Math.min(minSaving,saving);
    const I=Math.max(beta/2+S-d/2,1.5*d-beta/2-S-b-2*a)+delta+2*U;
    check(I<=4600&&I<S-delta,"type I");budgets++;
  }
  check((Math.max(-ell,(1200+ell-2600)/2,-(-200+2600)/2)/2+2*eps)===-218,"coarse saving");
  check(S-delta<5820,"final margin");
  return {convolution,floorChecks,windows,parity,budgets,minSavingUnits:minSaving,coarseSavingUnits:218,scale:S};
}
console.log(JSON.stringify(run()));
