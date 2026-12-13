function run(){
 const check=(b,m)=>{if(!b)throw Error(m)};
 const maxN=512,M=(2*maxN)**2,spf=new Int32Array(M+1),base=new Int32Array(M+1),exp=new Uint8Array(M+1),primes=[];
 for(let t=2;t<=M;t++){
   if(!spf[t]){spf[t]=t;primes.push(t);if(t*t<=M)for(let j=t*t;j<=M;j+=t)if(!spf[j])spf[j]=t;}
   const p=spf[t],q=t/p;if(q===1){base[t]=p;exp[t]=1;}else if(base[q]===p){base[t]=p;exp[t]=exp[q]+1;}
 }
 const W=(t,X,H)=>30*((t-X)/H)**2*(1-(t-X)/H)**2;
 let windows=0,physicalPairs=0,powerPairs=0,foldChecks=0,seriesChecks=0,identityChecks=0,spectralChecks=0,maskChecks=0,squareChecks=0,maxIdentityError=0,maxSpectralError=0;const rows=[];
 const primorial=n=>{let Q=1,k=0;while(Q*primes[k]<=n*n){Q*=primes[k++]}return {Q,k}};
 for(const N of [16,32,64,128,256,512]){
   const ps=primes.filter(p=>p<=N),L=Math.log(N),P=new Set(ps),masks=new Set();
   let sq=0,ss=0,maxPower=0,maxTail=0;
   for(let n=N;n<2*N;n++){
     const X=n*n,Y=(n+1)**2,H=Y-X,l=Math.log(n);let U=0,U0=0,tail=0,pow=0,shift=0,S=0,model=0,pc=0;
     for(let t=X+1;t<Y;t++){
       const p=spf[t],q=t/p;
       if(q>p&&base[q]===q&&exp[q]===1){
         const v=2*Math.log(p)*W(t,X,H);U+=v;
         if(P.has(p)){U0+=v;physicalPairs++}else tail+=v;
       }
     }
     for(const p of ps){
       const c=2*Math.log(p)/(2*l-Math.log(p));let tot=0,pp=0,prime=0;
       for(let m=Math.floor(X/p)+1;m*p<Y;m++){
         if(!base[m])continue;const z=W(m*p,X,H)*Math.log(base[m]);tot+=z;
         if(exp[m]===1){check(m>p,"ordered prime");prime+=z;shift+=c*z-2*Math.log(p)*W(m*p,X,H);}
         else{pp+=z;pc++;powerPairs++;check(m>=N,"cofactor lower bound");}
       }
       check(Math.abs((tot-pp)-prime)<1e-9,"fold split");foldChecks++;
       check(c>0&&c<=2+1e-14,"positive coefficients");
       let approx=0,x=Math.log(p)/(2*l),term=x;
       for(let k=1;k<=48;k++){approx+=2*term;term*=x}
       check(Math.abs(c-approx)<=2*x**49/(1-x)+2e-14,"geometric expansion");seriesChecks++;
       S+=c*tot;model+=c/p;pow+=c*pp;
     }
     const raw=S/H-model,er=Math.abs(S-(U0+pow+shift));maxIdentityError=Math.max(maxIdentityError,er);
     check(er<1e-8,"weighted decomposition");check(Math.abs(U-U0-tail)<1e-8,"frontier split");check(shift>=-1e-9&&pow>=0&&tail>=0,"signs");identityChecks+=3;
     check(shift<=2*H*H/(X*l)+1e-9,"prime-log shift bound");check(pc<=20*N**(2/3)*(1+L),"generous elementary power count");
     sq+=raw*raw;ss+=(U/H-2*Math.log(2))**2;maxPower=Math.max(maxPower,pow/H);maxTail=Math.max(maxTail,tail/H);windows++;
     // Test moving primorial masks at a larger finite budget n^2, not the asymptotic delta.
     const {Q,k}=primorial(n);masks.add(Q);const z=primes[k-1],A=Math.min(2*z,Math.floor(Math.sqrt(N)));
     let F=0,G=0;
     for(const a of primes){if(a>A)break;if(a<=z)continue;
       for(let m=Math.floor(X/(a*a))+1;m*a*a<Y;m++)if(base[m]===m){
         F+=Math.log(m)*W(m*a*a,X,H);squareChecks++;
       }
     }
     for(let t=X+1;t<Y;t++){
       let b=t,a=1;while(b>1){const p=spf[b];let e=0;while(b%p===0){b/=p;e++}a*=p**Math.floor(e/2)}
       if(a>z&&a<=A&&base[a]===a){const m=t/(a*a);if(base[m]===m)G+=Math.log(m)*W(t,X,H);}
     }
     check(Math.abs(F-G)<1e-8,"prime square fold physical");maskChecks++;
   }
   if(primes[primorial(N).k]>4)check(masks.size<=2,"at most two primorials");
   for(let k=1;k<=6;k++){
     const aa=ps.map(p=>(Math.log(p)/(2*L))**k/Math.sqrt(p));
     for(const g of [-2*N,-N,-17.5,0,8.125,N,2*N]){
       const a=aa.reduce((s,v,i)=>[s[0]+v*Math.cos(g*Math.log(ps[i])),s[1]-v*Math.sin(g*Math.log(ps[i]))],[0,0]),u=2*Math.log(N+.37);
       const direct=aa.reduce((s,v,i)=>s+v*Math.cos(g*(u-Math.log(ps[i]))),0),factor=a[0]*Math.cos(g*u)-a[1]*Math.sin(g*u);
       const er=Math.abs(direct-factor);maxSpectralError=Math.max(maxSpectralError,er);check(er<1e-9,"phase factorization");spectralChecks++;
     }
   }
   rows.push({N,rmsAggregatedError:Math.sqrt(sq/N),rmsFullU:Math.sqrt(ss/N),maxPowerNormalized:maxPower,maxFrontierNormalized:maxTail,primorialMasks:masks.size});
 }
 return {windows,physicalPairs,powerPairs,foldChecks,seriesChecks,identityChecks,spectralChecks,maskChecks,squareChecks,maxIdentityError,maxSpectralError,rows};
}
console.log(JSON.stringify(run(),null,2));
