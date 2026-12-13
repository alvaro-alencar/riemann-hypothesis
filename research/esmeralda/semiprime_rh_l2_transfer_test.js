// Etapa 114: teste finito da transferência L2 e do contramodelo de cauda.
function run(){
  function ok(x){if(!x)throw Error("assertion failed")}
  const abs=x=>x<0n?-x:x;
  const sq=x=>x*x;
  function w(n,p,x){
    const d=BigInt(p*x-n*n), H=BigInt(2*n+1);
    return d>0n&&d<H?sq(d*(H-d)):0n;
  }
  const M=4*256*256+2048, prime=new Uint8Array(M+1);
  prime.fill(1,2); for(let p=2;p*p<=M;p++)if(prime[p])for(let q=p*p;q<=M;q+=p)prime[q]=0;
  const pi=new Int32Array(M+1);for(let i=1;i<=M;i++)pi[i]=pi[i-1]+prime[i];
  let windows=0, pairs=0, fubini=0, cauchy=0, lipschitz=0, disjoint=0, triangle=0;
  const rows=[];
  for(const N of [32,64,128,256]){
    const U=new Float64Array(N), partial=new Float64Array(N), direct=new Float64Array(N), norms=new Float64Array(N);
    const P=Math.floor(N**.85);
    for(let p=2;p<2*N;p++)if(prime[p]){
      let last=-1;const h=Math.max(1,Math.floor(N**.8/p)); 
      for(let n=N;n<2*N;n++){
        if(p>n)continue;
        const a=Math.floor(n*n/p)+1,b=Math.floor(((n+1)*(n+1)-1)/p),H=BigInt(2*n+1);
        let S=0n,T=0n,sumWE=0n,sumE2=0n,maxW=0n,shift=0n;
        const center=Math.floor(h/Math.log(N*N/p));
        for(let x=a;x<=b;x++){
          const W=w(n,p,x);if(prime[x]&&x>p){S+=W;pairs++}
          if(p<=P){
            const c=BigInt(pi[x+h]-pi[x]), e=c-BigInt(center);
            T+=W*c;sumWE+=W*e;sumE2+=e*e;if(W>maxW)maxW=W;
          }
        }
        const val=60*Math.log(p)*Number(S)/Number(H**5n);
        U[n-N]+=val;
        if(p>P)continue;
        partial[n-N]+=val;direct[n-N]+=2*Math.log(p)/(p*Math.log(n*n/p));
        if(a<=b){ok(a>last);last=b;disjoint++}
        let C=0n;
        for(let q=a;q<=b+h;q++)if(prime[q]){
          for(let j=1;j<=h;j++){
            const delta=abs(w(n,p,q-j)-w(n,p,q));
            ok(30n*delta<=15n*BigInt(p*j)*H**3n);lipschitz++;
            shift+=delta;C+=w(n,p,q-j);
          }
        }
        ok(T===C);ok(abs(T-BigInt(h)*S)<=shift);fubini++;
        ok(sumWE*sumWE<=BigInt(Math.max(0,b-a+1))*maxW*maxW*sumE2);cauchy++;
        norms[n-N]+=Math.abs(val-2*Math.log(p)/(p*Math.log(n*n/p)));
      }
    }
    let rms=0, rmsFull=0, rmsAbs=0;
    for(let n=N;n<2*N;n++){
      let independently=0;
      for(let t=n*n+1;t<(n+1)*(n+1);t++){
        for(let p=2;p*p<t;p++)if(prime[p]&&t%p===0){
          if(prime[t/p])independently+=60*Math.log(p)*Number(w(n,1,t))/(2*n+1)**5;
          break;
        }
      }
      ok(Math.abs(independently-U[n-N])<1e-10);
      rms+=(partial[n-N]-direct[n-N])**2;
      rmsFull+=(U[n-N]-2*Math.log(2))**2;
      rmsAbs+=norms[n-N]**2; windows++;
    }
    ok(rms<=rmsAbs+1e-10);rows.push({N,P,rmsPartial:Math.sqrt(rms/N),rmsFull:Math.sqrt(rmsFull/N),rmsAbsoluteSum:Math.sqrt(rmsAbs/N)});
  }
  for(let n=2;n<=256;n++){
    const H=2*n+1;let prefix=0,area=0;
    for(let j=1;j<=2*H;j++){prefix+=j<=H?-1:1;ok(prefix<=0);area-=prefix;triangle++}
    ok(prefix===0&&area===H*H);
  }
  return {windows,pairs,fubini,cauchy,lipschitz,disjoint,triangle,rows};
}
console.log(JSON.stringify(run()));
