function run(){
 const assert=(b,s)=>{if(!b)throw Error(s)};
 let state=10023;const rnd=n=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state%n};
 const max=50000,lp=new Int32Array(max+1),lambda=new Int8Array(max+1),pr=[];lambda[1]=1;
 for(let i=2;i<=max;i++){if(!lp[i]){lp[i]=i;pr.push(i)}for(const p of pr){if(p>lp[i]||i*p>max)break;lp[i*p]=p}lambda[i]=-lambda[i/lp[i]]}
 const pref=new Int32Array(max+1);for(let i=1;i<=max;i++)pref[i]=pref[i-1]+lambda[i];
 const C=(n,k)=>{let a=1;if(k>n)return 0;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return Math.round(a)};
 let intervalCases=0,bonfTerms=0,pointChecks=0,convolution=0,rows=0,points=0,overlaps=0,phaseTerms=0,firstDerivativeChecks=0,nontrivialChecks=0,energyChecks=0,maxEnergyError=0,maxDerivativeRatio=0;
 for(const q of [2,3,5,7,11,13,19,23,31])for(let j=0;j<70;j++){
   const ps=pr.filter(p=>p<=q),x=1+rnd(max-2000),y=1+rnd(1800),k=2+2*rnd(4);
   let rough=0,poly=0,moment=0,mult=0,err=0;
   for(let n=x+1;n<=x+y;n++){
     let r=0;for(const p of ps)if(n%p===0)r++;
     let P=0;for(let l=0;l<=Math.min(k,r);l++)P+=(-1)**l*C(r,l);
     const ind=+(r===0);
     assert(Math.abs(ind-P)<=C(r,k),"Bonferroni pointwise");pointChecks++;
     rough+=ind*lambda[n];poly+=P*lambda[n];moment+=C(r,k);
   }
   function dfs(i,e,l){
     if(e>x+y)return;
     mult+=pref[Math.floor((x+y)/e)]-pref[Math.floor(x/e)];bonfTerms++;
     if(l===k){err+=Math.floor((x+y)/e)-Math.floor(x/e);return}
     for(let j=i;j<ps.length;j++)dfs(j+1,e*ps[j],l+1);
   }dfs(0,1,0);
   assert(poly===mult&&err===moment&&Math.abs(rough-mult)<=moment,"local signed convolution and moment");
   intervalCases++;convolution++;
 }
 for(const N of [120,250,500,1000])for(const [p,q] of [[2,3],[3,5],[5,7]])for(const h of [1,2,5]){
   const d=p*q,M=Math.min(N-1,3+Math.floor(Math.sqrt(N))),n0=N+rnd(N-M),n1=n0+M,A=n0*n0,B=n1*n1,k=1+rnd(p*p-1);
   const R=[],T=2*N,rr=new Float64Array(T+1),ii=new Float64Array(T+1);
   const beta=v=>((v*17+3)%7-3)/3,alpha=u=>((u*13+1)%5-2)/2;
   for(let v=1;v<=T;v++){
     const lo=Math.max(1,Math.floor(A/(d*v))+1,Math.floor(k*v/d)+1);
     const hi=Math.min(T,Math.floor((B-1)/(d*v)),Math.floor((d*v-1)/k));
     if(lo>hi)continue;
     assert(hi-lo+1<=4*M+1,"row length");
     R.push({v,lo,hi});rows++;
     for(let u=lo;u<=hi;u++){
       assert(A<d*u*v&&d*u*v<B&&k*v<d*u&&k*u<d*v&&u>N/d&&v>N/d,"exact band and support");points++;
       const f=2*Math.PI*h*Math.sqrt(d*u*v);rr[u]+=beta(v)*Math.cos(f);ii[u]+=beta(v)*Math.sin(f);
     }
   }
   let energy=0,re=0,im=0,expanded=0;
   for(let u=1;u<=T;u++){energy+=rr[u]**2+ii[u]**2;re+=alpha(u)*rr[u];im+=alpha(u)*ii[u]}
   for(const r of R)expanded+=beta(r.v)**2*(r.hi-r.lo+1);
   for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
     const r=R[i],s=R[j],gap=s.v-r.v;if(gap>4*M)break;
     const lo=Math.max(r.lo,s.lo),hi=Math.min(r.hi,s.hi);if(lo>hi)continue;
     assert(d*lo*gap<B-A&&gap<4*M,"overlap gap");overlaps++;
     let sr=0,si=0;
     const c=h*Math.sqrt(d)*gap/(Math.sqrt(s.v)+Math.sqrt(r.v));
     const delta=c/(2*Math.sqrt(hi)),upper=c/(2*Math.sqrt(lo));
     assert(delta+1e-12>=h*gap/(8*N)&&upper<=h*d**1.5*gap/(4*N)+1e-12,"phase derivative bounds");
     for(let u=lo;u<=hi;u++){const f=2*Math.PI*c*Math.sqrt(u);sr+=Math.cos(f);si+=Math.sin(f);phaseTerms++}
     expanded+=2*beta(r.v)*beta(s.v)*sr;
     if(upper<0.5){
       const bound=2/(Math.PI*delta);
       assert(Math.hypot(sr,si)<=bound+1e-7,"Kusmin-Landau diagnostic");
       firstDerivativeChecks++;if(bound<hi-lo+1)nontrivialChecks++;
       maxDerivativeRatio=Math.max(maxDerivativeRatio,Math.hypot(sr,si)/bound);
     }
   }
   const er=Math.abs(energy-expanded);maxEnergyError=Math.max(er,maxEnergyError);
   assert(er<1e-7*(1+energy),"expanded energy");assert(re*re+im*im<=T*energy+1e-6*(1+T*energy),"Cauchy Schwarz");energyChecks++;
 }
 return {intervalCases,bonfTerms,pointChecks,convolution,rows,points,overlaps,phaseTerms,firstDerivativeChecks,nontrivialChecks,energyChecks,maxEnergyError,maxDerivativeRatio};
}
console.log(JSON.stringify(run(),null,2));
