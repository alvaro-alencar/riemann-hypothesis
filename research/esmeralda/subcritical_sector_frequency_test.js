// Etapa 132: finite tests, not an asymptotic proof.
function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 function fac(t){let a=[];for(let p=2;p*p<=t;p++){if(t%p)continue;let e=0;while(t%p===0){t/=p;e++}a.push([p,e])}if(t>1)a.push([t,1]);return a}
 function local(p,e,u,L){let s=0;for(let j=0;j<=e;j++){let x=u*(e-2*j)*Math.log(p)/L;s+=(j%2?-1:1)*(e%2?Math.sin(x):Math.cos(x))}return s}
 function phase(a,u,L){let r=a.reduce((s,v)=>s+v[1]%2,0);return (r%4===0?1:-1)*a.reduce((s,[p,e])=>s*local(p,e,u,L),1)}
 function divs(a){let v=[[1,1]];for(const [p,e] of a){let b=[];for(const [d,s] of v)for(let j=0;j<=e;j++)b.push([d*p**j,s*(j%2?-1:1)]);v=b}return v}
 const freqs=[.01,.25,1,3,10,40,160],cs=[.125,.25,.5],etas=[.1,.4,Math.PI/8,.75,1],Ts=[8,32,128];
 let cases=0,repeated=0,phaseChecks=0,tiltChecks=0,tagChecks=0,integrals=0,maxTailRatio=0,maxPhaseError=0;
 const rows=[];
 for(const n of [32,64,128,256,512,1024]){
  const L=Math.log(n),H=2*n+1;let set=[];
  for(let t=n*n+1;t<(n+1)**2;t++){let a=fac(t),r=a.reduce((s,v)=>s+v[1]%2,0);if(!r||r%2)continue;let d=divs(a),v=(t-n*n)/H,W=30*v*v*(1-v)**2;let A=d.reduce((s,[q,l])=>s+(q<=n?l*Math.log(t/(q*q)):0),0);set.push({t,a,r,d,W,A});cases++;if(a.some(v=>v[1]>1))repeated++}
  for(const u of freqs){
   let S=new Map(),M=new Map();
   for(const x of set){let P=phase(x.a,u,L),D=x.d.reduce((s,[q,l])=>s+l*Math.cos(u*Math.log(x.t/(q*q))/L),0);maxPhaseError=Math.max(maxPhaseError,Math.abs(P-D));assert(Math.abs(P-D)<1e-9*x.d.length,"phase");phaseChecks++;let B=x.W*Math.abs(P);S.set(x.r,(S.get(x.r)||0)+B);
    for(const c of cs){let count=x.a.filter(([p,e])=>e%2&&e*Math.log(p)<=c*L).length;let key=c+":"+x.r;let [a,b]=M.get(key)||[0,0];M.set(key,[a+(count?B:0),b+count*B]);}
   }
   for(const eta of etas){let Z=set.reduce((s,x)=>s+x.W*Math.abs(phase(x.a,u,L))*eta**x.r,0);for(const [r,B] of S){assert(B*eta**r<=Z+1e-9,"tilt");tiltChecks++}}
   for(const [a,b] of M.values()){assert(a<=b+1e-10,"tag union");tagChecks++}
  }
  const sums={};for(const x of set){if(!sums[x.r])sums[x.r]=[0,0,0,0];sums[x.r][0]+=x.W*Math.abs(x.A)/H}
  for(const x of set.filter((_,i)=>i%17===0)){
   for(let h=0;h<Ts.length;h++){let T=Ts[h],steps=4096,dt=T/steps,s=0;for(let j=0;j<steps;j++){let u=(j+.5)*dt;s+=phase(x.a,u,L)/(u*u)*dt}let AT=-L/Math.PI*s,err=Math.abs(AT-x.A),bound=L*x.d.length/(Math.PI*T);maxTailRatio=Math.max(maxTailRatio,err/bound);assert(err<=bound+1e-5,"hard cutoff");integrals++}
  }
  rows.push({n,counts:[...new Set(set.map(x=>x.r))].sort((a,b)=>a-b).map(r=>[r,set.filter(x=>x.r===r).length,sums[r][0]])})
 }
 return {cases,repeated,phaseChecks,tiltChecks,tagChecks,integrals,maxPhaseError,maxTailRatio,rows}
}
console.log(JSON.stringify(run(),null,2));
