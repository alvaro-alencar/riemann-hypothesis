"use strict";
// Stage 104: finite checks of Mellin separation, complex smoothing and Abel summation.
function run(){
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]], scale=(a,x)=>[a[0]*x,a[1]*x], sub=(a,b)=>add(a,scale(b,-1)), abs=a=>Math.hypot(...a), e=x=>[Math.cos(2*Math.PI*x),Math.sin(2*Math.PI*x)];
 const check=(b,s)=>{if(!b)throw Error(s)};
 function factor(n){let l=1,pmin=Infinity;for(let p=2;p*p<=n;p++){while(n%p===0){l=-l;pmin=Math.min(pmin,p);n/=p}}if(n>1){l=-l;pmin=Math.min(pmin,n)}return [l,pmin]}
 const info=Array.from({length:2500},(_,i)=>i?factor(i):[0,0]);
 let rows=0,bands=0,phaseChecks=0,smoothingChecks=0,transposeChecks=0,abelChecks=0,kernelChecks=0,maxPhaseError=0,maxAbelError=0;
 const w=x=>30*x*x*(1-x)*(1-x);
 for(const j of [70,113,220,401,750,1200]) for(const M of [2,5,Math.floor(Math.sqrt(j))]) for(const [p,q] of [[2,3],[2,5],[3,5],[3,7],[5,11]]) for(const ell of [1,2,p,p*p-1]) for(const k of [-13,-1,0,1,7]) {
  const d=p*q,A=j*j,B=(j+M)**2,Umax=j+M,Umin=Math.max(1,Math.floor(j/d)),h=1+(j+M+p+q+ell)%7;
  const f=Array.from({length:Umax+h+1},(_,v)=>v&&info[v][1]>q?scale(e(k*j/2*Math.log(v/j)),info[v][0]):[0,0]);
  const g=Array.from({length:Umax+1},(_,v)=>{let z=[0,0];for(let a=1;a<=h;a++)z=add(z,f[v+a]);return scale(z,1/h)});
  const R=t=>{let x=(t-A)/(Math.sqrt(t)+j);return x-j*Math.log1p(x/j)};
  check(R(B)>=-1e-12&&R(B)<=M*M/(2*j)+1e-12,"residual upper bound");
  const T=A+Math.floor((B-A-1)*0.73);
  for(const kind of [0,1]){
   let smooth=[0,0],raw=[0,0],trans=[0,0],physical=[0,0],countU=0,byT=new Map(),byV=new Map();
   for(let u=Umin;u<=Umax;u++){
    if(info[u][1]<=q)continue;
    const alpha=scale(e(k*j/2*Math.log(d*u/j)),kind?info[u][0]:1);
    const lo=Math.max(Umin,Math.floor(A/(d*u))+1,Math.floor(ell*u/d)+1),hi=Math.min(Umax,Math.floor(T/(d*u)),Math.ceil(d*u/ell)-1);
    let z=[0,0],zz=[0,0];if(hi>=lo)countU++;
    for(let v=lo;v<=hi;v++){
     let t=d*u*v;check(A<t&&t<=T&&ell*v<d*u&&ell*u<d*v,"band");bands++;
     z=add(z,f[v]);zz=add(zz,g[v]);byV.set(v,add(byV.get(v)||[0,0],alpha));
     if(info[v][1]<=q)continue;
     const a=mul(alpha,f[v]), sign=info[v][0]*(kind?info[u][0]:1), b=scale(e(k*(Math.sqrt(t)-j)),sign);
     const err=abs(sub(b,mul(a,e(k*R(t)))));maxPhaseError=Math.max(maxPhaseError,err);check(err<1e-8,"phase separation");phaseChecks++;
     byT.set(t,add(byT.get(t)||[0,0],a));physical=add(physical,b);
     const n=Math.floor(Math.sqrt(t)),H=2*n+1,x=(t-n*n)/H,y=(t-n*n)/(Math.sqrt(t)+n);check(Math.abs(w(x)-w(y))<=15/(4*H)+1e-12,"kernel replacement");kernelChecks++;
    }
    check(abs(sub(z,zz))<=h+1+1e-8,"smoothing per band");smoothingChecks++;raw=add(raw,mul(alpha,z));smooth=add(smooth,mul(alpha,zz));
   }
   check(abs(sub(raw,smooth))<=(h+1)*countU+1e-7,"smoothing total");
   for(const [v,a] of byV)trans=add(trans,mul(a,g[v]));
   check(abs(sub(smooth,trans))<1e-7,"transpose");transposeChecks++;
   let prefix=[0,0],abel=[0,0],maxPrefix=0,prevR=0,prevWeight=[1,0],variation=0;
   for(const [t,a] of [...byT].sort((x,y)=>x[0]-y[0])){
    const r=R(t),weight=e(k*r);check(r>=prevR-1e-12,"monotone residual");
    abel=add(abel,mul(prefix,sub(prevWeight,weight)));variation+=abs(sub(prevWeight,weight));prefix=add(prefix,a);maxPrefix=Math.max(maxPrefix,abs(prefix));prevR=r;prevWeight=weight;
   }
   abel=add(abel,mul(prefix,prevWeight));
   const error=abs(sub(abel,physical));maxAbelError=Math.max(maxAbelError,error);check(error<1e-6,"Abel identity");
   check(variation<=Math.PI*Math.abs(k)*M*M/j+1e-8,"variation");check(abs(physical)<=maxPrefix*(1+variation)+1e-6,"Abel majorant");abelChecks++;rows++;
  }
 }
 return {rows,bands,phaseChecks,smoothingChecks,transposeChecks,abelChecks,kernelChecks,maxPhaseError,maxAbelError}
}
console.log(JSON.stringify(run(),null,2));
