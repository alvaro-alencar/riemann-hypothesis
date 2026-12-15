"use strict";
function run(){
 const assert=(x,msg)=>{if(!x)throw Error(msg)};
 const T=(a,b,x)=>Math.max(0,Math.min(2*a,a+b-Math.abs(x)));
 let geom=0, points=0;
 for(let a=1;a<=16;a++)for(let b=a;b<=24;b++)for(let c=b;c<=b+a+8;c++){
   let sum=0,prev=0;
   for(let x=-a-b-c;x<=a+b+c;x++){
     const f=T(a,b,x-c)-T(a,b,x+c);
     assert(f*x>=0,"sign"); const v=Math.abs(f);
     if(x>-a-b-c)sum+=prev+v;
     prev=v;points++;
   }
   assert(sum===4*(4*a*b-Math.max(0,a+b-c)**2),"area");
   geom++;
 }
 const limit=240000, spf=new Int32Array(limit+1);
 for(let p=2;p<=limit;p++)if(!spf[p])for(let j=p;j<=limit;j+=p)if(!spf[j])spf[j]=p;
 const divs=ps=>{let ds=[[1n,1]];for(const p of ps)ds=ds.concat(ds.map(([h,s])=>[h*BigInt(p),-s]));return ds};
 function mul(acc,u,v,sign){if(sign===1){acc[0]*=u;acc[1]*=v}else{acc[0]*=v;acc[1]*=u}}
 function tent(p,q,U,V){const lo=U<V?U:V,hi=U<V?V:U; const num=p*q*lo;if(num<=hi)return [1n,1n];if(num>=p*p*hi)return [p*p,1n];return [num,hi]}
 let cases=0,terms=0,overlap=0;
 for(let t=2;t<=limit;t++){
   let k=t,ps=[],sf=true;
   while(k>1){let p=spf[k];k/=p;if(k%p===0){sf=false;break}ps.push(p)}
   if(!sf||ps.length<4||ps.length%2)continue;
   let a=[1n,1n],b=[1n,1n],tt=BigInt(t);
   for(const [h,s] of divs(ps))if(h*h<tt)mul(a,tt,h*h,s);
   const [p,q,r]=ps.slice(0,3).map(BigInt),rest=tt/(p*q*r);
   if(r<p*q)overlap++;
   for(const [U,s] of divs(ps.slice(3))){
     const V=rest/U;
     let [x,y]=tent(p,q,U,r*V);mul(b,x,y,s);
     [x,y]=tent(p,q,r*U,V);mul(b,x,y,-s);terms++;
   }
   assert(a[0]*b[1]===a[1]*b[0],"arithmetic "+t);cases++;
 }
 function saving(K,M){let s=0,h=(1-1/K)/M;for(let i=0;i<M;i++){const u=1/K+(i+.5)*h;s+=(Math.log1p(u)-u+u*u/2)*Math.log(K*u)/u}return s*h}
 const diagnostics=[1.5,2,3,4,6].map(K=>{const d=saving(K,200000);assert(Math.abs(d-saving(K,100000))<1e-9,"quadrature");return {K,old:2*(Math.log(K)+1/K-1),saving:d,new:2*(Math.log(K)+1/K-1)-d}});
 return {limit,geom,points,cases,terms,overlap,diagnostics};
}
const a=run(),b=run();if(JSON.stringify(a)!==JSON.stringify(b))throw Error("repeat");console.log(JSON.stringify(a));
