// Testes finitos da Etapa 65; nao certificam estimativas assintoticas.
function run(){
 const N=16384,sp=new Int32Array(N+1),mu=new Int32Array(N+1),la=new Int32Array(N+1),ell=new Int32Array(N+1),ds=Array.from({length:N+1},()=>[]);
 mu[1]=la[1]=1;
 for(let p=2;p<=N;p++)if(!sp[p])for(let j=p;j<=N;j+=p)if(!sp[j])sp[j]=p;
 for(let t=2;t<=N;t++){let p=sp[t],v=t/p;mu[t]=v%p? -mu[v]:0;la[t]=-la[v];ell[t]=ell[v]+p%13+1;}
 for(let d=1;d<=N;d++)for(let t=d;t<=N;t+=d)ds[t].push(d);
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
 const check=(x,msg)=>{if(!x)throw Error(msg);};
 let va=0,ex=0,odd=0,weighted=0;
 for(let M of [1,6,35,210])for(let U of [2,9,40]){
  const f=t=>gcd(t,M)===1?mu[t]:0;
  for(let t=1;t<=N;t++){
   let s=2*(t<=U?f(t):0);
   for(let a of ds[t])if(f(a))for(let b of ds[t/a])if(f(b)&&gcd(t/a/b,M)===1){
    if(a<=U&&b<=U)s-=f(a)*f(b);
    if(a>U&&b>U)s+=f(a)*f(b);
   }
   check(s===f(t),"restricted Vaughan");va++;
  }
 }
 for(let Q of [1,6,35,210]){
  let totals=new Map();
  for(let t=2;t<=N;t++){
   let n=Math.floor(Math.sqrt(t));if(n*n===t)continue;
   let direct=[0,0],expanded=[0,0];
   for(let d of ds[t]){if(d>n)break;let m=t/d,L=ell[m]-ell[d];
    if(mu[t]&&gcd(t,Q)===1){direct[0]+=la[d];direct[1]+=la[d]*L;}
    for(let k of ds[gcd(d,m)])if(mu[k]&&gcd(k,Q)===1){
     let u=d/k,v=m/k,M=k*Q;
     if(!mu[u]||gcd(u,M)!==1)continue;
     for(let a of ds[v]){if(a*a>v)break;if(v%(a*a)||!mu[a]||gcd(a,M)!==1)continue;
      for(let e of ds[gcd(v/(a*a),M)])if(mu[e]){
       let c=mu[u]*mu[a]*mu[e];expanded[0]+=c;expanded[1]+=c*L;
      }
     }
    }
   }
   check(direct[0]===expanded[0]&&direct[1]===expanded[1],"squarefree expansion");ex++;
   if(mu[t]&&gcd(t,Q)===1&&la[t]===-1){check(direct[1]===(sp[t]===t?ell[t]:0),"odd projection");odd++;}
   let H=BigInt(2*n+1),i=BigInt(t-n*n),w=30n*i*i*(H-i)*(H-i);
   if(!totals.has(n))totals.set(n,[0n,0n,0n,0n]);
   let z=totals.get(n);for(let j=0;j<2;j++){z[j]+=w*BigInt(direct[j]);z[j+2]+=w*BigInt(expanded[j]);}
  }
  for(let z of totals.values()){check(z[0]===z[2]&&z[1]===z[3],"weighted");weighted++;}
 }
 // All exponents in units 1/100000; epsilon=1 unit.
 const target=100000-1/4;
 const budgets={typeI:70000+13,typeII:98000,small:100000-10,high:100000-4,nonzero:99500+48,physical:100000-3/4,restore:100000-1};
 for(let [name,x] of Object.entries(budgets))check(x<target,name);
 return {N,va,ex,odd,weighted,budgets};
}
console.log(JSON.stringify(run()));
