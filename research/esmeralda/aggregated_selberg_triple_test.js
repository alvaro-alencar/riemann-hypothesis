function run(){
  const check=(x,m)=>{if(!x)throw Error(m)};
  const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
  const lcm=(a,b)=>a/gcd(a,b)*b;
  const mu=m=>{let s=1;for(let p=2;p*p<=m;p++)if(m%p===0){m/=p;s=-s;if(m%p===0)return 0;}return m>1?-s:s};
  const phi=m=>{let a=m,r=m;for(let p=2;p*p<=a;p++)if(a%p===0){r=r/p*(p-1);while(a%p===0)a/=p;}return a>1?r/a*(a-1):r};
  function weights(L){
    let C=1n;for(let s=1;s<=L;s++)C=lcm(C,BigInt(phi(s)));
    const G=Array.from({length:L},(_,j)=>BigInt(mu(j+1)**2)*C/BigInt(phi(j+1))).reduce((a,b)=>a+b,0n);
    const w=[0n];for(let i=1;i<=L;i++){let z=0n;for(let k=1;i*k<=L;k++)z+=BigInt(mu(k)*mu(i*k))*C/BigInt(phi(i*k));w.push(BigInt(i)*z);}
    const a=new Map();for(let i=1;i<=L;i++)for(let j=1;j<=L;j++){const d=lcm(i,j);a.set(d,(a.get(d)||0n)+w[i]*w[j]);}
    return {C,G,w,a};
  }
  let diagonals=0,limits=0,local=0,grouped=0,geometry=0,coverage=0,expChecks=0;
  for(let L=1;L<=40;L++){
    const {C,G,w,a}=weights(L);check(w[1]===G,"lambda1");for(let i=1;i<=L;i++){check(w[i]>=-G&&w[i]<=G,"weight bound");limits++;}
    let M=1n;for(const d of a.keys())M=lcm(M,BigInt(d));
    let s=0n;for(const [d,c]of a)s+=c*(M/BigInt(d));check(s===M*C*G,"diagonal");diagonals++;
    for(let m=1;m<=400;m++){let x=0n,z=0n;for(let i=1;i<=L;i++)if(m%i===0)x+=w[i];for(const [d,c]of a)if(m%d===0)z+=c;check(x*x===z,"lcm grouping");if(Array.from({length:L-1},(_,j)=>j+2).every(i=>m%i!==0))check(x===G,"rough identity");local++;}
  }
  // Rational exponents in units 1/4800; D0=n^1/4, b=35/48.
  const N=4800,b=3500,c=2900,v=2400;
  const powers=[N/2+b/2+v/4,N/4+b/2+3*v/4,b+v/2,b+v-N/2];
  for(const e of powers){check(e+15<N*0.995,"large box budget");expChecks++;}
  const r=0.99-b/N;check(1+(0.02-r)/4+0.003<0.995,"small U first");expChecks++;
  check(1-c/N/4+0.003<0.995,"small U second");expChecks++;
  check(1-r/2+0.003<0.995,"small U third");expChecks++;
  check(0.5+0.003<0.995&&0.98+0.001<0.995,"small U fourth and short products");expChecks+=2;
  check(248n*4n<1015n,"strict rational margin");
  // J bound = (1/3)*(8/29+16/35)
  check(248n*3n*29n*35n===1015n*(8n*35n+16n*29n),"rational chord");expChecks++;
  function primes(n){const a=new Uint8Array(n+1),p=[];for(let i=2;i<=n;i++)if(!a[i]){p.push(i);if(i*i<=n)for(let j=i*i;j<=n;j+=i)a[j]=1;}return p;}
  const rows=[];
  for(const n of [128,256,512,1024,2048,4096,8192,16384,32768,65536]){
    const X=n*n,H=2*n+1,B=X+H,ps=primes(n),L=Math.floor(n**.25),{G,w,a}=weights(L);
    const wn=Array.from({length:H},(_,i)=>30n*BigInt(i)**2n*BigInt(H-i)**2n),den=Number(BigInt(H)**4n);
    const f=Array.from({length:H},()=>[]),rem=Array.from({length:H},(_,i)=>X+i);
    for(const p of ps)for(let t=(Math.floor(X/p)+1)*p;t<B;t+=p){while(rem[t-X]%p===0){f[t-X].push(p);rem[t-X]/=p;}}
    let T=0,cover=0,triples=0;const NB=BigInt(n),BB=BigInt(B);
    const y=p=>Math.max(0,(Math.log(p)/Math.log(n)-29/48)/(3/16));
    for(let i=1;i<H;i++){if(rem[i]>1)f[i].push(rem[i]);const g=f[i];if(g.length!==3||new Set(g).size!==3)continue;
      if((BigInt(g[0])*BigInt(g[1]))**48n<=NB**61n)continue;
      triples++;for(const p of g){check((BigInt(p)*BB)**24n>NB**61n,"lower geometry");check(BigInt(p)**48n*NB**61n<BB**48n,"upper geometry");geometry+=2;}
      const z=g.reduce((s,p)=>s+y(p),0);check(z>=1-1e-12,"coverage");coverage++;
      const W=Number(wn[i])/den;T+=W;cover+=W*z;
    }
    let direct=0,expanded=0,main=0;
    for(const p of ps){const pb=BigInt(p);if(pb**48n<=NB**29n||pb**48n*NB**61n>=BB**48n)continue;let s=0n,z=0n;
      for(let t=(Math.floor(X/p)+1)*p;t<B;t+=p){const m=t/p;let k=0n;for(let j=1;j<=L;j++)if(m%j===0)k+=w[j];s+=wn[t-X]*k*k;}
      for(const [d,k]of a){if(!k)continue;const pd=p*d;for(let t=(Math.floor(X/pd)+1)*pd;t<B;t+=pd)z+=k*wn[t-X];}
      check(s===z,"weighted grouping");grouped++;
      direct+=y(p)*Number(s)/den/Number(G*G);
      expanded+=y(p)*Number(z)/den/Number(G*G);
      const {C}=weights(L);main+=y(p)*H/p*Number(C)/Number(G);
    }
    check(T<=cover+1e-10&&cover<=direct+1e-10,"positive cover");
    rows.push({n,L,triples,T:T*Math.log(n)/H,cover:cover*Math.log(n)/H,sieve:direct*Math.log(n)/H,main:main*Math.log(n)/H,error:(expanded-main)*Math.log(n)/H});
  }
  return {diagonals,limits,local,grouped,geometry,coverage,expChecks,rows};
}
console.log(JSON.stringify(run(),null,2));
