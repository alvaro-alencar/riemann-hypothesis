function run(){
 const cap=100000, mark=new Uint8Array(cap+1), p=[];
 for(let i=2;i<=cap;i++){if(!mark[i]){p.push(i);if(i*i<=cap)for(let j=i*i;j<=cap;j+=i)mark[j]=1;}}
 const m=p.length, logs=p.map(Math.log), inv=p.map(x=>1/(x*x));
 const S=new Float64Array(m+1), T=new Float64Array(m+1), V=new Float64Array(m+1);
 for(let i=m-1;i>=0;i--){S[i]=S[i+1]+inv[i];T[i]=T[i+1]+logs[i]*inv[i];V[i]=V[i+1]+logs[i]**2*inv[i];}
 const lower=x=>{let a=0,b=m;while(a<b){let c=(a+b)>>1;if(p[c]<=x)a=c+1;else b=c;}return a;};
 function calc(z,Y,limit){
  let weighted=0,old=0,count=0;
  const end=lower(limit);
  for(let k=lower(Y);k<end;k++){
   const l=p[k],ll=logs[k];
   for(let i=lower(Math.max(z,Math.sqrt(l)));i<k-1;i++){
    const r=p[i],lr=logs[i],gap=Math.log(r*r/l), base=inv[i]*inv[k], h=lr+ll;
    const s0=S[i+1]-S[k], s1=T[i+1]-T[k], s2=V[i+1]-V[k];
    weighted+=base*gap*(h*s0+s1);
    old+=base*(h*h*s0+2*h*s1+s2);
    count+=k-i-1;
   }
  }
  return {weighted,old,count};
 }
 let directChecks=0;
 for(const Y of [5,11,23,37,61])for(const z of [2,3,5]){
  let w=0,o=0,c=0;
  for(let k=0;k<lower(100);k++)for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
   const r=p[i],s=p[j],l=p[k];if(r<=z||l<=Y||l>=r*r)continue;
   const a=Math.log(r*s*l),b=1/(r*r*s*s*l*l);
   w+=b*a*Math.log(r*r/l);o+=b*a*a;c++;
  }
  const v=calc(z,Y,100);
  if(v.count!==c||Math.abs(v.weighted-w)>1e-12*Math.max(w,1e-30)||Math.abs(v.old-o)>1e-12*Math.max(o,1e-30))throw Error("direct");
  directChecks++;
 }
 const rows=[];
 for(const Y of [64,256,1024,4096,16384]){
  const z=Math.floor(Math.sqrt(Y)),v=calc(z,Y,cap);
  rows.push({Y,z,count:v.count,scaledNew:v.weighted*Y*Y*Math.log(Y)**2,scaledOld:v.old*Y*Y*Math.log(Y),oldOverNew:v.old/v.weighted});
 }
 return {cap,primes:m,directChecks,rows};
}
console.log(JSON.stringify(run(),null,2));
