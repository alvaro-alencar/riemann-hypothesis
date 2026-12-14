"use strict";
function run(){
 const N=1025*1025, sp=new Int32Array(N+1);
 for(let p=2;p<=N;p++)if(!sp[p])for(let k=p;k<=N;k+=p)if(!sp[k])sp[k]=p;
 const factor=t=>{const f=[];while(t>1){const p=sp[t];let e=0;while(t%p===0){t/=p;e++}f.push([p,e])}return f};
 const conv=(a,b)=>a.flatMap(([x,c])=>b.map(([y,d])=>[x+y,c*d]));
 const poly=(f,w)=>f.reduce((a,[p,e])=>conv(a,Array.from({length:e+1},(_,i)=>[(e-2*i)*w(p),(-1)**i])),[[0,1]]);
 const residual=(f,w)=>f.reduce((a,[p,e])=>{const h=e>>1;if(!h)return a;return conv(a,e%2?Array.from({length:h+1},(_,i)=>[(2*h-4*i)*w(p),1]):Array.from({length:2*h+1},(_,i)=>[(2*h-2*i)*w(p),(-1)**i]))},[[0,1]]);
 const hinge=a=>a.reduce((s,[x,c])=>s+c*Math.max(0,x),0);
 const map=a=>{let m=new Map();for(const [x,c] of a)m.set(x,(m.get(x)||0)+c);return [...m].filter(x=>x[1]).sort((x,y)=>x[0]-y[0])};
 const check=(v,msg)=>{if(!v)throw Error(msg)};
 let cases=0,repeated=0,overlap=0,localized=0,phaseChecks=0,exactChecks=0,maxRatio=0, rows=[];
 for(const n of [32,64,128,256,512,1024]){
  const L=Math.log(n), H=2*n+1, row={n,repeated:0,exactlyLocalZero:0,absMass:0,errorMass:0};
  for(let t=n*n+1;t<(n+1)*(n+1);t++){
   const f=factor(t), b=f.filter(x=>x[1]%2).map(([p])=>[p,1]), j=b.length;if(j<2||j%2)continue;cases++;
   let a=1,m=1,D=1;for(const [p,e] of f){const h=e>>1;a*=p**h;D*=2*h+1;if(e%2)m*=h+1}
   if(a===1)continue;repeated++;row.repeated++;if(f.some(x=>x[1]>=3&&x[1]%2))overlap++;
   const T=poly(f,p=>p), B=poly(b,p=>p), R=residual(f,p=>p), C=conv(B,R);
   check(JSON.stringify(map(T))===JSON.stringify(map(C)),"Laurent");exactChecks++;
   check(R.reduce((s,x)=>s+x[1],0)===m,"multiplicity");exactChecks++;
   const err=hinge(T)-m*hinge(B), twice=B.reduce((s,[x,c])=>s+R.reduce((q,[y,d])=>q+c*d*Math.max(0,Math.abs(y)-Math.abs(x)),0),0);
   check(2*err===twice,"localization");exactChecks++;
   const radius=Math.max(...R.map(x=>Math.abs(x[0])));
   if(B.every(x=>Math.abs(x[0])>=radius)){check(err===0,"support");localized++;exactChecks++}
   const Tl=poly(f,Math.log), Bl=poly(b,Math.log), Rl=residual(f,Math.log), A=hinge(Tl), Ac=m*hinge(Bl);
   const realLoc=Bl.reduce((s,[x,c])=>s+Rl.reduce((q,[y,d])=>q+c*d*Math.max(0,Math.abs(y)-Math.abs(x)),0),0)/2;
   check(Math.abs(A-Ac-realLoc)<1e-9,"real localization");
   if(Bl.every(x=>Math.abs(x[0])>=2*Math.log(a))){check(Math.abs(A-Ac)<1e-9,"real support");row.exactlyLocalZero++}
   const v=(t-n*n)/H,W=30*v*v*(1-v)*(1-v);
   row.absMass+=W*Math.abs(A)/H;row.errorMass+=W*Math.abs(A-Ac)/H;
   for(const u of [0,.01,.2,1,3,10,30,100]){
    const val=arr=>arr.reduce((s,[x,c])=>s+c*Math.cos(u*x/L),0);
    const rr=val(Rl), pb=val(Bl), pt=val(Tl);
    check(Math.abs(pt-pb*rr)<1e-8,"real phase");
    const bound=2*D*Math.min(1,(u*Math.log(a)/L)**2);
    check(Math.abs(rr-m)<=bound+1e-9,"quadratic bound");
    if(bound>0)maxRatio=Math.max(maxRatio,Math.abs(rr-m)/bound);phaseChecks++;
   }
  }rows.push(row)
 }
 return {cases,repeated,overlap,localized,exactChecks,phaseChecks,maxRatio,rows}
}
console.log(JSON.stringify(run(),null,2));
