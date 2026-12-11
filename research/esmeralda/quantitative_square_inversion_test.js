// Etapa 64: finite checks, not a certification of asymptotic estimates.
function run(){
 const N=262144,sp=new Int32Array(N+1),mu=new Int8Array(N+1),la=new Int8Array(N+1),om=new Int8Array(N+1),ell=new Int32Array(N+1),pp=new Int32Array(N+1);
 mu[1]=la[1]=1;
 for(let p=2;p<=N;p++)if(!sp[p])for(let j=p;j<=N;j+=p)if(!sp[j])sp[j]=p;
 for(let t=2;t<=N;t++){let p=sp[t],m=t/p;la[t]=-la[m];mu[t]=m%p===0?0:-mu[m];om[t]=om[m]+(m%p!==0);ell[t]=ell[m]+p%13+1;pp[t]=m===1||pp[m]===p?p:0;}
 const A0=new Int32Array(N+1),A=new Int32Array(N+1),Ar=new Float64Array(N+1),C0=new Int32Array(N+1),C=new Int32Array(N+1),Cr=new Float64Array(N+1),D0=new Int32Array(N+1),D=new Int32Array(N+1);
 function gcd(a,b){while(b){let c=a%b;a=b;b=c;}return a;}
 function check(b,msg){if(!b)throw Error(msg);}
 let pairs=0,fold=0,odd=0,cut=0,weighted=0,tail=0,exponents=0;
 for(let d=1;d*d<N;d++)for(let t=d*(d+1);t<=N;t+=d){const s=t/d;A0[t]+=la[d];A[t]+=la[d]*(ell[s]-ell[d]);Ar[t]+=la[d]*Math.log(s/d);const w=la[d]*(1<<om[gcd(d,s)]);D0[t]+=w;D[t]+=w*(ell[s]-ell[d]);pairs++;}
 for(let a=1;a*a<=N;a++)if(mu[a])for(let t=a*a;t<=N;t+=a*a){const u=t/(a*a);C0[t]+=mu[a]*A0[u];C[t]+=mu[a]*A[u];Cr[t]+=mu[a]*Ar[u];}
 for(let t=2;t<=N;t++){check(C0[t]===D0[t]&&C[t]===D[t],"direct inversion "+t);fold++;if(la[t]===-1){check(C[t]===(pp[t]?pp[t]%13+1:0),"odd primepower "+t);odd++;}else if(Math.floor(Math.sqrt(t))**2!==t)check(C0[t]===0,"even count "+t);}
 const reports=[];
 for(const n of [16,32,64,128,256,511]){
  const X=n*n,H=2*n+1,B=(n+1)**2;const w=t=>30n*BigInt(t-X)**2n*BigInt(B-t)**2n;
  for(let a=1;a<=n;a++)for(let t=Math.floor(X/(a*a))+1;t*a*a<B;t++){check(Math.floor(Math.sqrt(t))===Math.floor(n/a),"rescaled cutoff");cut++;}
  for(const Q of [1,30,210,2310]){
   let c0=0n,c1=0n,c2=0n,s=0n,v0=0n,v1=0n,real=0;
   for(let t=X+1;t<B;t++)if(gcd(t,Q)===1){const wt=w(t);c0+=wt*BigInt(C0[t]);c1+=wt*BigInt(C[t]);if(la[t]===1)c2+=wt*BigInt(C[t]);if(pp[t])s+=wt*BigInt(pp[t]%13+1);real+=Number(wt)/H**4*Cr[t];}
   for(let a=1;a<=n;a++)if(mu[a]&&gcd(a,Q)===1)for(let t=Math.floor(X/(a*a))+1;t*a*a<B;t++)if(gcd(t,Q)===1){const wt=w(t*a*a)*BigInt(mu[a]);v0+=wt*BigInt(A0[t]);v1+=wt*BigInt(A[t]);}
   check(c0===v0&&c1===v1&&c1===c2+s,"weighted "+n+" "+Q);weighted++;
   if([128,256,511].includes(n)&&[1,210].includes(Q))reports.push({n,Q,corrected:real/H});
  }
  for(const T of [1,2,4,8,16,32])if(T<=n){const Y=Math.floor(n**(2/3));let count=0;for(let a=T+1;a<=n;a++)count+=Math.floor((B-1)/(a*a))-Math.floor(X/(a*a));check(BigInt(count*T)<=BigInt(H+T*(Y+Math.floor(B/(Y+1)**2))),"tail");tail++;}
 }
 // exponent units 1/40000; delta=4 units, eta=1 unit
 const u=40000,d=4,eta=1,lem=200;
 const checks=[
 [u-400+d,u-lem], // square-index tail (n^(1-.01+delta))
 [Math.round(.71*u)+7*d,u-lem], // Type I
 [u-Math.round(.02*u)+d+Math.round(.003*u),u-lem], // Type II incl log boxes and b
 [u-6*d+3*d,u-eta], // small d and sum a,e
 [u-8*d+3*d,u-eta], // high frequencies
 [u-lem+26*d,u-eta], // surviving modes
 [u-d+d/4,u-eta], // physical tail, prior to log
 [u-d,u-eta], // Euler restoration
 [u+d-(u-d)/4,u-eta] // RH zero mode
 ];
 for(const [x,y] of checks){check(x<y,"exponent budget");exponents++;}
 return {N,pairs,fold,odd,cut,weighted,tail,exponents,reports};
}
console.log(JSON.stringify(run()));
