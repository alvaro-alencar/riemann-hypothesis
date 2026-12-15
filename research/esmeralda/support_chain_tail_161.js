// Esmeralda 161: finite chain lower bound and directed integer DP, Node.js, no dependencies.
function certify(M=64,T=16){
 const S=1n<<60n,B=BigInt(M),J=(7+T)*M;
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const z=()=>Array(J+1).fill(0n),ceil=(a,b)=>(a+b-1n)/b;
 const floor=(a,b)=>a>=0n?a/b:-ceil(-a,b);
 const abs=a=>a<0n?-a:a;
 let checks=0,sharp=0;
 for(let n=1;n<=32;n++)for(let d=1;d<=32;d++){
   let q=BigInt(Math.ceil(n/d)), f=Array.from({length:n},(_,i)=>BigInt((i*i+7*i+n*d)%17-8));
   const norm=a=>a.reduce((s,v)=>s+abs(v),0n);
   const diff=a=>Array.from({length:n+d},(_,i)=>(a[i]??0n)-(a[i-d]??0n));
   assert(q*norm(diff(f))>=2n*norm(f),"chain");checks++;
   f=Array.from({length:n},(_,i)=>i%d===0?1n:0n);
   assert(q*norm(diff(f))===2n*norm(f),"sharp chain");sharp++;
 }
 let U=z(),P=z(),L=z();
 assert(S%B===0n,"M must divide scale");
 for(let j=M+1;j<=2*M;j++) U[j]=P[j]=L[j]=S/B;
 const sum=a=>a.reduce((s,v)=>s+v,0n);
 let transitions=0,baseline=[];
 for(let k=1;k<=5;k++){
   const un=z(),pn=z(),ln=z();
   for(let j=M+1;j<=(k+1)*M;j++){
     const d=BigInt(j)**2n;
     for(let l=1;l<=j;l++){
       const p=BigInt(2*l-1),i=M+l,c=BigInt(Math.ceil(l/M));
       un[i]+=ceil(U[j]*p,d);
       pn[i]+=P[j]*p/d;
       ln[i]+=L[j]*p/(d*c);
       transitions++;
     }
   }
   if(k<=2)for(let j=M+1;j<=(k+2)*M;j++){
     const a=k===1?3n:2n,b=k===1?4n:3n;
     const v=pn[j]*a/b;if(v>ln[j])ln[j]=v;
   }
   U=un;P=pn;L=ln;
   assert(sum(U)>=S&&sum(P)<=S&&sum(L)<=S,"mass bounds");
   for(let j=0;j<=J;j++)assert(L[j]<=U[j],"bucket bounds");
   baseline.push(Number(sum(L))/Number(S));
 }
 const m5=150632786332304n*(S/(1n<<48n));
 assert(sum(L)<=m5&&sum(U)>=m5,"dual feasible");
 let F=Array(J+1).fill(S), total=Array(7*M+1).fill(S), kernels=0;
 function dual(w){
   let ids=Array.from({length:6*M},(_,i)=>M+1+i);
   ids.sort((a,b)=>w[a]<w[b]?-1:w[a]>w[b]?1:0);
   let remaining=m5-sum(L),lambda=0n;
   for(const j of ids){
     lambda=w[j];const cap=U[j]-L[j];
     if(cap>=remaining)break;
     remaining-=cap;
   }
   assert(lambda>=0n,"lambda");
   let v=lambda*m5;
   for(const j of ids){const d=w[j]-lambda;v+=(d>=0n?L[j]:U[j])*d;}
   return floor(v,S);
 }
 let individual=[];
 for(let t=1;t<=T;t++){
   const next=z(),max=J-t*M;let prefix=0n;
   for(let j=1;j<=max;j++){
     prefix+=BigInt(2*j-1)*F[M+j]/BigInt(Math.ceil(j/M));
     next[j]=prefix/(BigInt(j)**2n);
     kernels++;
   }
   F=next;
   for(let j=M+1;j<=7*M;j++)total[j]+=F[j];
   individual.push({k:5+t,units:String(dual(F)),lower:Number(dual(F))/Number(S)});
 }
 const partial=dual(total), early=S+floor(963766483n*S,1000000000n)+floor(962012687n*S,1000000000n)+floor(865926649n*S,1000000000n)+floor(726608455n*S,1000000000n);
 const bound=early+partial;
 assert(bound*100n>556n*S,"target >5.56");
 return {M,T,scale:String(S),checks,sharp,transitions,kernels,baseline,individual,partialUnits:String(partial),partial:Number(partial)/Number(S),boundUnits:String(bound),bound:Number(bound)/Number(S)};
}
if(typeof process!=='undefined') console.log(JSON.stringify([certify(),certify(32,12)],null,2));
