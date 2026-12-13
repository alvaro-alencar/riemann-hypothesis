function run(){
 const assert=(b,s)=>{if(!b)throw Error(s)};
 const max=1024*1024+1,spf=new Int32Array(max+1);
 for(let i=2;i<=max;i++)if(!spf[i]){spf[i]=i;if(i*i<=max)for(let j=i*i;j<=max;j+=i)if(!spf[j])spf[j]=i}
 const prime=x=>x>=2&&spf[x]===x,fac=t=>{let a=[];while(t>1){let p=spf[t],k=0;while(t%p===0){t/=p;k++}a.push([p,k])}return a};
 const lam=new Float64Array(max+1);for(let i=2;i<=max;i++){let p=spf[i],t=i;while(t%p===0)t/=p;if(t===1)lam[i]=Math.log(p)}
 const near=(a,b,tol=1e-9)=>Math.abs(a-b)<=tol*(1+Math.abs(a)+Math.abs(b));
 const W=(n,t)=>{let v=(t-n*n)/(2*n+1);return v<=0||v>=1?0:30*v*v*(1-v)*(1-v)};
 let divisorChecks=0,offdiagChecks=0,antichainChecks=0,windows=0,semiprimes=0,powerPairs=0,foldChecks=0,identityChecks=0,vanishingChecks=0,vanishingRepeated=0,squareMasks=0,maxIdentityError=0;
 const rows=[];
 for(let m=2;m<=4096;m++){let s=0;for(const [p,k] of fac(m))for(let j=1;j<=k;j++)s+=lam[p**j];assert(near(s,Math.log(m)),"Mangoldt divisor identity");divisorChecks++}
 for(const D of [16,31,64,128,256,512]){
   let H=0;for(let k=2;k<=D;k++)H+=lam[k]/k;
   for(let seed=0;seed<12;seed++){
     let re=new Float64Array(D+1),im=new Float64Array(D+1);
     for(let d=1;d<=D;d++){re[d]=Math.sin(d*(seed+1)*.91);im[d]=Math.cos(d*(seed+2)*.37)}
     let A=0,Sre=0,Sim=0,absolute=0,left=0,right=0;
     for(let d=1;d<=D;d++)A+=(re[d]**2+im[d]**2)/d;
     for(let k=2;k<=D;k++)if(lam[k])for(let d=1;k*d<=D;d++){
       let m=k*d,w=lam[k]/m;
       Sre+=w*(re[m]*re[d]+im[m]*im[d]);Sim+=w*(re[m]*im[d]-im[m]*re[d]);
       absolute+=w*Math.hypot(re[m],im[m])*Math.hypot(re[d],im[d]);
       left+=w*(re[m]**2+im[m]**2);right+=w*(re[d]**2+im[d]**2);
     }
     assert(Math.hypot(Sre,Sim)<=absolute+1e-9&&absolute<=(left+right)/2+1e-9,"offdiag Young");
     assert(left<=A*Math.log(D)+1e-9&&right<=A*H+1e-9,"divisor and harmonic bounds");offdiagChecks++;
     for(const mode of [1,2,3]){
       const support=d=>mode===1?prime(d):mode===2?Number.isInteger(Math.sqrt(d))&&prime(Math.sqrt(d)):fac(d).reduce((v,[p,k])=>v+k,0)===3;
       let cnt=0;for(let d=1;d<=D;d++)if(support(d))for(let k=2;k*d<=D;k++)if(lam[k]&&support(k*d))cnt++;
       assert(cnt===0,"fixed Omega antichain");antichainChecks++;
     }
   }
 }
 function verifyVanish(t,f,n){
   const q=f[f.length-1][0],odd=f.filter(([p,k])=>k%2).length;
   if(q<=n||odd<4||odd%2)return;
   assert(f[f.length-1][1]===1,"largest exponent");let num=1n,den=1n;
   function rec(i,d,sgn){if(i===f.length){if(d<=n){if(sgn===1){num*=BigInt(t);den*=BigInt(d)**2n}else{den*=BigInt(t);num*=BigInt(d)**2n}}return}
     const [p,k]=f[i];for(let j=0;j<=k;j++)rec(i+1,d*p**j,j%2?-sgn:sgn)}
   rec(0,1,1);assert(num===den,"large prime sector exact vanishing");vanishingChecks++;if(f.some(([p,k])=>k>1))vanishingRepeated++;
 }
 for(const N of [16,32,64,128,256,512]){
   const D=Math.max(2,Math.floor(N/Math.log(N))),L=Math.log(N),ps=[];for(let p=2;p<=D;p++)if(prime(p))ps.push(p);
   let e2=0,full2=0,maxTail=0,meanCenter=0;
   for(let n=N;n<2*N;n++){
     const H=2*n+1;let full=0,partial=0,powers=0,logErr=0,aggreg=0,center=0,physical=0;
     for(let t=n*n+1;t<(n+1)**2;t++){
       const f=fac(t);verifyVanish(t,f,n);
       if(f.length===2&&f[0][1]===1&&f[1][1]===1){let p=f[0][0],q=f[1][0];full+=2*Math.log(p)*W(n,t);semiprimes++;if(p<=D)partial+=2*Math.log(p)*W(n,t)}
     }
     for(const p of ps){
       const c=2*Math.log(p)/(2*Math.log(n)-Math.log(p));let B=0;
       for(let m=Math.floor(n*n/p)+1;p*m<(n+1)**2;m++)if(lam[m]){
          const w=W(n,p*m);B+=lam[m]*w;
          if(prime(m)){assert(m>p,"ordered pair");physical+=2*Math.log(p)*w;logErr+=c*(Math.log(m)-Math.log(n*n/p))*w}
          else {powers+=c*lam[m]*w;powerPairs++}
       }
       aggreg+=c*(B/H-1/p);center+=c/p;foldChecks++;
     }
     const err=Math.abs(aggreg+center-(partial+powers+logErr)/H);
     assert(near(physical,partial)&&err<1e-9&&logErr>=-1e-10&&full>=partial-1e-9,"truncated identity");identityChecks++;maxIdentityError=Math.max(maxIdentityError,err);
     e2+=aggreg**2;full2+=(full/H-2*Math.log(2))**2;maxTail=Math.max(maxTail,(full-partial)/H);meanCenter+=center;windows++;
     // finite primorial budget, deliberately larger than asymptotic n^delta
     let Q=1,z=1;for(let p=2;p<=n;p++)if(prime(p)){if(Q*p>n*n)break;Q*=p;z=p}
     const A=Math.min(z*z-1,Math.floor(2*z));let sum=0,direct=0;
     for(let a=z+1;a<=A;a++)if(prime(a)){for(let m=Math.floor(n*n/(a*a))+1;a*a*m<(n+1)**2;m++)if(lam[m])sum+=lam[m]*W(n,a*a*m)}
     for(let t=n*n+1;t<(n+1)**2;t++)for(const [a,k] of fac(t))if(k>=2&&a>z&&a<=A)direct+=lam[t/(a*a)]*W(n,t);
     assert(near(sum,direct),"prime-square mask fold");squareMasks++;
   }
   rows.push({N,D,rmsTruncated:Math.sqrt(e2/N),rmsFull:Math.sqrt(full2/N),maxTail,meanCenter:meanCenter/N});
 }
 return {divisorChecks,offdiagChecks,antichainChecks,windows,semiprimes,powerPairs,foldChecks,identityChecks,vanishingChecks,vanishingRepeated,squareMasks,maxIdentityError,rows};
}
console.log(JSON.stringify(run(),null,2));
