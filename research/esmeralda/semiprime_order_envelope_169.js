"use strict";
function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
 const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
 const add=([a,b],[c,d])=>f(a*d+c*b,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>f(a*c,b*d), div=(a,[c,d])=>mul(a,f(d,c)), cmp=([a,b],[c,d])=>a*d-c*b;
 const one=f(1), two=f(2), eps=f(1,10000);
 const sigma0=(u,r)=>add(div(sub(one,u),two),div(sub(mul(f(r+1,2),u),one),f(8*(2**r-1))));
 const best=u=>cmp(sigma0(u,3),sigma0(u,2))>=0n?sigma0(u,3):sigma0(u,2);
 let budgets=0,iwChecks=0;
 for(let i=7000;i<=9000;i++){
   const u=f(i,10000);
   for(const r of [2,3]){
     const B=f(4*(2**r-1)),s=sub(sigma0(u,r),eps),k=add(sub(add(u,mul(two,s)),one),eps);
     const e1=add(sub(u,k),mul(two,s));
     const e2=add(add(u,div(add(sub(two,mul(f(r+3,2),u)),k),B)),mul(sub(two,div(two,B)),s));
     assert(cmp(e1,sub(one,eps))===0n,"truncation");
     assert(cmp(e2,sub(one,mul(sub(two,div(one,B)),eps)))===0n,"Fourier");
     assert(cmp(s,f(0))>0n && cmp(k,f(0))>0n,"positive parameters");
     assert(cmp(add(mul(f(5),u),mul(f(6),s)),f(6))<0n,"GR domain");
     assert(cmp(add(div(u,two),mul(two,s)),one)<0n,"prime powers");
     budgets++;
   }
   for(let r=0;r<=20;r++){
     const B=4*(2**(r+2)-2)+2*r+1;
     const corr=div(sub(f(r+1),mul(f(r+2),u)),f(B));
     assert(cmp(corr,f(1,254))<=0n,"Iwaniec bound");
     assert(cmp(best(u),add(div(sub(one,u),two),corr))>0n,"strict improvement");
     iwChecks++;
   }
 }
 assert(cmp(sigma0(f(8,9),2),sigma0(f(8,9),3))===0n,"crossing");
 const N=10000,scale=10n**12n,step=f(1,5*N);
 let lower=0n,upper=0n,oldLower=0n;
 for(let i=0;i<N;i++){
   const l=add(f(7,10),mul(f(i),step)),r=add(l,step);
   const a=mul(step,div(two,best(l))),b=mul(step,div(two,best(r)));
   lower+=scale*a[0]/a[1];upper+=(scale*b[0]+b[1]-1n)/b[1];
   const c=mul(step,div(two,add(div(sub(one,l),two),f(1,254))));
   oldLower+=scale*c[0]/c[1];
 }
 assert(upper<3850n*10n**9n,"upper certificate");
 assert(oldLower>4194n*10n**9n,"old lower certificate");
 const factors=t=>{let x=t,out=[];for(let p=2;p*p<=x;p++){if(x%p)continue;let e=0;while(x%p===0){x/=p;e++}out.push([p,e])}if(x>1)out.push([x,1]);return out};
 let folds=0,repeated=0,windows=0;
 for(let n=40;n<=600;n+=4){
   windows++;
   for(let t=n*n+1;t<(n+1)*(n+1);t++){
     const fs=factors(t),odd=fs.filter(z=>z[1]%2);
     if(odd.length!==2)continue;
     const p=odd[0][0],q=odd[1][0],P=BigInt(p)**10n;
     if(P<=BigInt(n)**7n||P>BigInt(n)**9n)continue;
     const a=fs.reduce((z,[r,e])=>z*r**Math.floor(e/2),1);
     if(a>=p||a*a*p>n)continue;
     assert(q>n,"large cofactor");
     const vec=fs.map(()=>0),ex=fs.map(()=>0);
     function visit(i,d,sgn){
       if(i===fs.length){if(d<=n)for(let k=0;k<fs.length;k++)vec[k]+=sgn*(fs[k][1]-2*ex[k]);return}
       const [r,e]=fs[i];for(let j=0;j<=e;j++){ex[i]=j;visit(i+1,d*r**j,sgn*(j%2?-1:1))}
     }
     visit(0,1,1);
     assert(vec.every((z,k)=>z===(fs[k][0]===p?2:0)),"centered coefficient");
     folds++;if(a>1)repeated++;
   }
 }
 return {budgets,iwChecks,rectangles:N,lower:String(lower),upper:String(upper),oldLower:String(oldLower),scale:String(scale),windows,folds,repeated};
}
console.log(JSON.stringify(run()));
