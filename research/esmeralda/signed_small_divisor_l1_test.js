function run() {
  const N=8192, spf=new Int32Array(N+1), mu=new Int8Array(N+1), lam=new Int8Array(N+1), wt=new Int32Array(N+1);
  const div=Array.from({length:N+1},()=>[]);
  for(let p=2;p<=N;p++) if(!spf[p]) for(let m=p;m<=N;m+=p) if(!spf[m]) spf[m]=p;
  mu[1]=lam[1]=1;
  for(let t=2;t<=N;t++){const p=spf[t],v=t/p;mu[t]=v%p===0?0:-mu[v];lam[t]=-lam[v];wt[t]=wt[v]+1+p%13;}
  for(let d=1;d<=N;d++) for(let t=d;t<=N;t+=d) div[t].push(d);
  function gcd(a,b){while(b){const r=a%b;a=b;b=r;}return a;}
  function ck(x,msg){if(!x)throw Error(msg);}
  let allocations=0, projections=0, expansions=0, weighted=0, budgets=0;
  const Qs=[1,2,6,15], wins=new Map();
  for(let t=2;t<=N;t++){
    let n=Math.floor(Math.sqrt(t)); if(n*n===t)continue;
    let a0=0,a1=0;
    for(const d of div[t])if(d<=n){a0+=lam[d];a1+=lam[d]*(wt[t]-2*wt[d]);}
    if(mu[t] && lam[t]===-1 && spf[t]!==t){ck(a1===0,"odd composite");projections++;}
    for(const D of div[t])if(D>1&&D<=48&&mu[D]){
      const vtot=t/D;
      for(const Q of Qs){
        let r0=0,r1=0, msum=0;
        for(const D1 of div[D]){
          msum+=mu[D1]; let x0=0,x1=0,y0=0,y1=0;
          for(const u of div[vtot]){
            if(D1*u>n)continue;
            const v=vtot/u, L=wt[t]-2*wt[D1*u];
            if(gcd(u,v)===1&&gcd(vtot,D*Q)===1&&gcd(D,Q)===1){
              const c=mu[D1]*mu[u]*mu[v]*mu[v];x0+=c;x1+=c*L;
            }
            if(gcd(D,Q)!==1)continue;
            for(const k of div[gcd(u,v)])if(mu[k]&&gcd(k,D*Q)===1){
              const r=u/k,s=v/k,M=k*D*Q;
              if(!mu[r]||gcd(r,M)!==1)continue;
              for(const a of div[s]){
                if(a*a>s)break;
                if(s%(a*a)||gcd(a,M)!==1||!mu[a])continue;
                for(const e of div[s/(a*a)])if(M%e===0){
                  const c=mu[D1]*mu[a]*mu[e]*mu[r];y0+=c;y1+=c*L;
                }
              }
            }
          }
          ck(x0===y0&&x1===y1,"allocation "+[t,D,D1,Q,x0,x1,y0,y1]);allocations++;
          r0+=y0;r1+=y1;
        }
        ck(msum===0,"Mobius cancellation");
        const ind=mu[t]!==0&&gcd(t,Q)===1?1:0;
        ck(r0===ind*a0&&r1===ind*a1,"expansion");expansions++;
        if(n>=16&&n%4===0){
          const h=BigInt(t-n*n),H=BigInt(2*n+1),W=h*h*(H-h)*(H-h);
          const key=[n,D,Q].join(",");const z=wins.get(key)||[0n,0n,0n,0n];
          z[0]+=W*BigInt(r0);z[1]+=W*BigInt(r1);z[2]+=W*BigInt(ind*a0);z[3]+=W*BigInt(ind*a1);wins.set(key,z);
        }
      }
    }
  }
  for(const z of wins.values()){ck(z[0]===z[2]&&z[1]===z[3],"window");weighted++;}
  // Exponents in units of 1/10^7: epsilon=100, delta=1.
  const B=10000000,E=100,c=1,eta=25;
  for(const x of [E/2+2*c, E+E/2+2*c, 2*E+E+ c, E+E/2+2*c]){
    ck(x<4*E,"parameter");budgets++;
  }
  for(const x of [B-E/2+E/8, B-14*E, B-7*E, 9950000+46*E, B-E/2]){
    ck(x<B-eta,"saving");budgets++;
  }
  ck(eta-2*c>0,"summation");budgets++;
  return {allocations,projections,expansions,weighted,budgets};
}
console.log(JSON.stringify(run()));
