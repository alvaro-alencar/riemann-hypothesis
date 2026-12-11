// Etapa 59. Node.js, sem dependências.
function run(){
 const L=4*1024*1024,spf=new Int32Array(L+1);
 for(let p=2;p<=L;p++)if(!spf[p]){spf[p]=p;if(p*p<=L)for(let j=p*p;j<=L;j+=p)if(!spf[j])spf[j]=p;}
 const w=v=>30*v*v*(1-v)*(1-v),assert=(b,m)=>{if(!b)throw Error(m);};
 // Limites racionais exatos: log(r)=2 sum y^(2j+1)/(2j+1).
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function frac(a,b){const g=gcd(a<0n?-a:a,b);return [a/g,b/g];}
 const add=([a,b],[c,d])=>frac(a*d+b*c,b*d);
 const lt=([a,b],[c,d])=>a*d<c*b;
 function bounds(r,s){
  const y=r-s,z=r+s; let lo=[0n,1n];
  for(let j=0n;j<10n;j++){let k=2n*j+1n;lo=add(lo,frac(2n*y**k,k*z**k));}
  return [lo,add(lo,frac(2n*y**21n,21n*z**19n*(z*z-y*y)))];
 }
 const [l1,h1]=bounds(25n,9n),[l2,h2]=bounds(289n,175n);
 assert(lt([10216n,10000n],l1)&&lt(h2,[5017n,10000n]),'log bounds');
 const Dhi=add(frac(-3n*l1[0],10n*l1[1]),frac(17n*h2[0],10n*h2[1]));
 assert(lt(Dhi,[547n,1000n]),'strict dual gap');
 let checks=0,triples=0,semis=0; const out=[];
 for(const N of [128,256,512,1024]){
  const X=N*N,Y=4*X,logX=Math.log(X), rows=Array.from({length:N},()=>({P:0,B:0,S:0,T:0,C:0,semi:0}));
  let P=0,B=0,C=0,Pu=0,Bu=0,Cu=0;
  for(let t=X+1;t<Y;t++){
   const n=Math.floor(Math.sqrt(t)),h=t-n*n;if(!h)continue;
   const wt=w(h/(2*n+1)),p=spf[t],q=t/p, row=rows[n-N];
   if(p===t){const f=Math.log(t)/logX-.45; P+=wt*f;Pu+=f;C+=wt;Cu++;row.P+=wt*f;row.C+=wt;row.S+=wt*Math.log(t)/logX;continue;}
   if(p**4<=n)continue; // p>n^(1/4), integer comparison
   if(p<q&&spf[q]===q){
    const f=2*Math.log(p)/logX-.3;semis++;
    const a=BigInt(p)**20n,b=BigInt(X)**3n;
    assert(Math.sign(f)===(a>b?1:a<b?-1:0)||Math.abs(f)<1e-12,'sign');
    B+=wt*Math.abs(f);Bu+=Math.abs(f);row.B+=wt*Math.abs(f);row.semi+=wt;
   }else{
    const r=q/spf[q],s=spf[q];
    if(p<s&&s<r&&spf[r]===r&&r<p*s){
     // Explicit divisor sum, integer exponents for log weights:
     let A0=0,coef=[0,0,0],ps=[p,s,r];
     for(let mask=0;mask<8;mask++){let d=1,k=0;for(let j=0;j<3;j++)if(mask>>j&1){d*=ps[j];k++;}
      if(d*d>=t)continue;let sign=k%2?-1:1;A0+=sign;
      for(let j=0;j<3;j++)coef[j]+=sign*(1-2*(mask>>j&1));
     }
     assert(A0===-2&&coef.every(x=>x===0),'triple annihilation');triples++;row.T+=wt;
    }
   }
  }
  // Exact dual algebra with synthetic integer log weights, all 27 ternary deltas.
  for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
   const dp=-1,ds=a-1,dt=b-1,logp=2+c;
   // Scale by 20; prime log normalized to 1, semi log normalized to 2*logp/20.
   const dA=20*dp+2*logp*ds,dA0=dp-2*dt,dM=dp+ds+dt;
   const dual=2*dA-12*dM-6*dA0;
   assert(dual===22*dp+(4*logp-12)*ds,'dual algebra');
   assert(dual<=-22+Math.abs(4*logp-12),'dual bound');checks++;
  }
  out.push({N,uniformGap:(Pu-Bu)/Cu,smoothGap:(P-B)/C,windowsPositive:rows.filter(r=>r.P>r.B).length,windows:N});
 }
 return {logUpperApprox:.3*Math.log(9/25)+1.7*Math.log(289/175),checks,triples,semis,out};
}
console.log(JSON.stringify(run(),null,2));
