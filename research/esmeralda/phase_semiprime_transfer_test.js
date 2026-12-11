// Etapa 58: semiprimos, capacidade logarítmica e modelo global. Node.js.
function run(){
 const L=4*1024*1024,spf=new Int32Array(L+1),pr=[];
 for(let p=2;p<=L;p++)if(!spf[p]){spf[p]=p;pr.push(p);if(p*p<=L)for(let j=p*p;j<=L;j+=p)if(!spf[j])spf[j]=p;}
 const w=u=>30*u*u*(1-u)*(1-u),modes=[1,2,3,4],out=[];let verified=0;
 for(const N of [128,256,512,1024]){
  const X=N*N,Y=4*X,c=.25,z=X**(c/2),M2=2*Math.log(2*(1-c/2)),S=[0,0],P=[0,0],Sp=[0,0],Tp=[0,0];
  let count=0, grouped=0,cut=0;const direct=modes.map(()=>[0,0]),other=modes.map(()=>[0,0]),seen=new Set();
  for(let t=X+1;t<Y;t++){
   const p=spf[t],q=t/p,n=Math.floor(Math.sqrt(t)),v=(t-n*n)/(2*n+1),wt=w(v);
   if(p===t){S[0]+=Math.log(t);S[1]+=wt*Math.log(t);P[0]++;P[1]+=wt;continue;}
   if(p<q&&spf[q]===q){
    if((p>n**c)!==(p>z))cut++;
    if(p>n**c){Sp[0]+=2*Math.log(p);Sp[1]+=wt*2*Math.log(p);}
    if(p>z){count++;seen.add(t);modes.forEach((k,i)=>{const a=2*Math.PI*k*Math.sqrt(t),b=2*Math.log(p);direct[i][0]+=b*Math.cos(a);direct[i][1]+=b*Math.sin(a);});}
   }
   const r=q/spf[q],s=spf[q];
   if(p<s&&s<r&&spf[r]===r&&r<p*s&&p>n**c){Tp[0]+=2;Tp[1]+=2*wt;}
  }
  for(const p of pr){if(p>=2*N)break;if(p<=z)continue;
   // Independent enumerate q via the SPF table, not the t loop.
   for(let q=Math.max(p+1,Math.floor(X/p)+1);q<=Math.floor((Y-1)/p);q++){
    if(spf[q]!==q)continue;const t=p*q;
    if(!seen.delete(t))throw Error('duplicate or absent');grouped++;verified++;
    modes.forEach((k,i)=>{const a=2*Math.PI*k*Math.sqrt(t),b=2*Math.log(p);other[i][0]+=b*Math.cos(a);other[i][1]+=b*Math.sin(a);});
   }
  }
  if(count!==grouped||seen.size)throw Error('count');
  modes.forEach((k,i)=>{if(Math.hypot(direct[i][0]-other[i][0],direct[i][1]-other[i][1])>1e-5)throw Error('mode');});
  out.push({N,count,cut,uniformEven:Sp[0]/S[0],smoothEven:Sp[1]/S[1],
    uniformOdd:Tp[0]/P[0],smoothOdd:Tp[1]/P[1],M2,
    normalizedModeMagnitudes:direct.map(v=>Math.hypot(...v)/Sp[0])});
 }
 return {verified,out};
}
console.log(JSON.stringify(run(),null,2));
