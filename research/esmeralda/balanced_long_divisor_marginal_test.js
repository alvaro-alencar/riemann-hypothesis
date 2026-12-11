function run(){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 const mu=x=>{let s=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;s=-s;if(x%p===0)return 0;}return x>1?-s:s};
 const primes=N=>{let a=new Uint8Array(N+1),ps=[];for(let i=2;i<=N;i++)if(!a[i]){ps.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)a[j]=1;}return ps};
 const divs=x=>{const a=[];for(let i=1;i*i<=x;i++)if(x%i===0){a.push(i);if(i*i!==x)a.push(x/i);}return a};
 const w=v=>v>0&&v<1?30*v*v*(1-v)*(1-v):0;
 const centeredFT=u=>{
   const s=2*Math.PI*u;
   if(Math.abs(u)<0.5){
     let sum=0,term=1;
     for(let j=0;j<16;j++){
       sum+=term*15/((2*j+1)*(2*j+3)*(2*j+5));
       term*=-((s/2)**2)/((2*j+1)*(2*j+2));
     }
     return sum;
   }
   return -120*Math.sin(s/2)/s**3-720*Math.cos(s/2)/s**4+1440*Math.sin(s/2)/s**5;
 };
 let exact=0,trunc=0,group=0,geo=0,expo=0,fourier=0,maxFourier=0,pointwise=0;
 const rows=[];
 for(const n of [64,128,256,512,1024,4096,16384]){
   const X=n*n,H=2*n+1,B=X+H,ps=primes(n),sf=new Uint8Array(H).fill(1),sq=new Int32Array(H);
   const weights=Array.from({length:H},(_,i)=>30n*BigInt(i)**2n*BigInt(H-i)**2n);
   for(const p of ps)for(let t=(Math.floor(X/(p*p))+1)*p*p;t<B;t+=p*p)sf[t-X]=0;
   for(let a=1;a<=n;a++){const m=mu(a);if(m)for(let t=(Math.floor(X/(a*a))+1)*a*a;t<B;t+=a*a)sq[t-X]+=m;}
   for(let i=1;i<H;i++){ck(sf[i]===sq[i],"square inversion pointwise");pointwise++;}
   const cap=Math.floor(n**1.1),lo=n**.25,T=Math.min(3,Math.floor(lo));
   const factors=Array.from({length:H},()=>[]);
   for(const p of ps)if(p>lo)for(let t=(Math.floor(X/p)+1)*p;t<B;t+=p)factors[t-X].push(p);
   const mul=(d,filter=()=>true)=>{let s=0n;for(let t=(Math.floor(X/d)+1)*d;t<B;t+=d)if(filter(t))s+=weights[t-X];return s};
   for(const Q of [1,30]){
     const ds=new Map(),ws=new Map();let rep=0,ordered=0,main=0,observed=0;
     const rho=6/Math.PI**2*ps.filter(p=>Q%p===0).reduce((a,p)=>a*p/(p+1),1);
     for(const p of ps)if(p>lo&&gcd(p,Q)===1)for(const q of ps){
       if(p*q>cap)break;if(q<=lo||gcd(q,Q)!==1||p*q<=n)continue;
       const d=p*q;ck(BigInt(d)**10n<=BigInt(n)**11n,"product geometry");geo++;
       ds.set(d,(ds.get(d)||0)+1);
       ws.set(d,(ws.get(d)||0)+((p%7)-3)*((q%5)-2));
       if(p===q){rep++;continue;}
       ordered++;main+=H*rho/((p+1)*(q+1));
     }
     const norm=Number(BigInt(H)**4n),es=divs(Q).filter(e=>mu(e)!==0);
     let directSigned=0n,groupSigned=0n;
     for(const [d,c] of ds){
       const real=mul(d,t=>gcd(t,Q)===1&&sf[t-X]);
       if(Number.isInteger(Math.sqrt(d)))ck(real===0n,"repeated support");
       let expanded=0n;
       for(let t=(Math.floor(X/d)+1)*d;t<B;t+=d)if(gcd(t,Q)===1)expanded+=BigInt(sq[t-X])*weights[t-X];
       ck(real===expanded,"square inversion");exact++;
       let A=0n,C=0n;
       for(let a=1;a<=T;a++)if(gcd(a,Q)===1&&mu(a)!==0){
         A+=BigInt(mu(a))*mul(d,t=>gcd(t,Q)===1&&t%(a*a)===0);
         ck(gcd(a,d)===1,"small a coprime");
         for(const e of es)C+=BigInt(mu(a)*mu(e))*mul(a*a*e*d);
       }
       ck(A===C,"truncated product");trunc++;
       groupSigned+=BigInt(ws.get(d))*real;
       observed+=c*Number(real)/norm;
     }
     for(let t=X+1;t<B;t++)if(sf[t-X]&&gcd(t,Q)===1){
       const pp=factors[t-X];
       for(const p of pp)for(const q of pp)if(p!==q&&p*q>n&&p*q<=cap)directSigned+=BigInt(((p%7)-3)*((q%5)-2))*weights[t-X];
     }
     ck(directSigned===groupSigned,"grouped incidence");group++;
     rows.push({n,Q,ordered,rep,observed:observed/H,main:main/H,scaled:(observed-main)*Math.log(n)/H});
   }
   for(const b of [1,2,9,30])for(const d of [n+1,cap]){
      const U=b*d/H,K=10000;
      let direct=0;
      for(let j=Math.floor(X/(b*d))+1;j*(b*d)<B;j++)direct+=w((b*d*j-X)/H);
      let spectral=1/U;
      for(let h=1;h<=K;h++){
        const u=h/U;
        spectral+=2/U*centeredFT(u)*Math.cos(2*Math.PI*h*(X/(b*d)+1/(2*U)));
      }
      const err=Math.abs(spectral-direct);maxFourier=Math.max(maxFourier,err);
      const tail=2/U*(120*(U/(2*Math.PI))**3/(2*K*K)+720*(U/(2*Math.PI))**4/(3*K**3)+1440*(U/(2*Math.PI))**5/(4*K**4));
      ck(err<=tail+1e-9,"Poisson numerical");fourier++;
   }
 }
 const den=400000,eps=4,eta=1,sigma=40000,ell=88000;
 const e1=den+sigma-ell/2,e2=5*(den+sigma)/8+(den+ell)/4,e3=9*(den+sigma)/8-den/4;
 for(const e of [e1,e2,e3]){ck(e+2*eps<den*199/200,"nonzero budget");expo++;}
 for(const e of [den-eps+eps/4,2*den/3+eps/4,den-eps,den-den/4]){ck(e<den-eta,"physical and zero-mode budget");expo++;}
 ck(ell<den/4,"block length");expo++;
 ck(2*eps<den/4,"square cut");expo++;
 return {pointwise,exact,trunc,group,geo,expo,fourier,maxFourier,rows};
}
console.log(JSON.stringify(run(),null,2));
