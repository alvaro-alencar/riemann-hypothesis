'use strict';
// Synthetic additive integer weights, not logarithms. Finite tests only.
function run(){
 const limit=90000,spf=new Int32Array(limit+1);
 for(let p=2;p<=limit;p++)if(!spf[p])for(let t=p;t<=limit;t+=p)if(!spf[t])spf[t]=p;
 function facts(t){let a=[];while(t>1){let p=spf[t];a.push(p);t/=p;}return a;}
 function weight(p){return BigInt(p);}
 function parts(ps){let arr=[{n:1,w:0n,s:1n}];for(const p of ps)arr=arr.concat(arr.map(x=>({n:x.n*p,w:x.w+weight(p),s:-x.s})));return arr;}
 function pos(x){return x>0n?x:0n;} function abs(x){return x<0n?-x:x;}
 let cases=0,odd=0,quartets=0,witnesses=0,windows=0,patternChecks=0,tailChecks=0;
 for(let n=20;n<=290;n+=3){windows++;let H=2*n+1;for(const Y of [7,17,31]){
 const direct=new Map(),grouped=new Map();
 for(let t=n*n+1;t<(n+1)*(n+1);t++){
  const ps=facts(t);if(new Set(ps).size!==ps.length)continue;
  const sm=ps.filter(p=>p<=Y);if(sm.length<2)continue;
  const [p,q,...m]=sm;const res=ps.filter(p=>p>Y),d=sm.reduce((x,y)=>x*y,1);
  const a=weight(p),b=weight(q),mw=m.reduce((x,y)=>x+weight(y),0n),total=ps.reduce((x,y)=>x+weight(y),0n);
  const A=parts(ps).reduce((s,v)=>s+v.s*pos(total-2n*v.w),0n);
  const E=ps.length%2?0n:A;
  let B=0n;
  const rw=res.reduce((x,y)=>x+weight(y),0n);
  for(const c of parts(m))for(const U of parts(res)){
   const x=2n*c.w-mw+2n*U.w-rw;
   const tau=pos(a+b-abs(x));const T=tau<2n*a?tau:2n*a;
   B+=c.s*U.s*T;quartets++;
  }
  if(B!==E)throw Error("parity projector");
  if(abs(E)>BigInt(2**(ps.length-1))*a)throw Error("anchor bound");
  cases++;if(ps.length%2)odd++;
  const j=BigInt(t-n*n),w=j*j*(BigInt(H)-j)**2n;
  direct.set(d,(direct.get(d)||0n)+w*E);grouped.set(d,(grouped.get(d)||0n)+w*B);
  for(const R of [Y**3,Y**4]){
   if(d<=R||p*q>R/Y)continue;
   let f=p*q;for(const r of m){if(f>R/Y)break;f*=r;}
   if(!(f>R/Y&&f<=R&&d%f===0&&f%(p*q)===0))throw Error("crossing");
   if(facts(t/f).some(r=>r<=q))throw Error("rough cofactor");
   witnesses++;tailChecks++;
  }
 }
 for(const [d,v] of direct){if(grouped.get(d)!==v)throw Error("pattern");patternChecks++;}
 }}
 // Verify graded Bonferroni product and exact local quadratic expansion.
 function choose(n,k){if(k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
 let bonf=0,quadratic=0;
 for(let r=0;r<=12;r++)for(let s=0;s<=12;s++)for(let k=0;k<=8;k+=2){
 const P=(r,k)=>{let z=0n;for(let i=0;i<=k;i++)z+=(i%2?-1n:1n)*choose(r,i);return z;};
 const u=P(r,k),v=P(s,k+2),I=r+s===0?1n:0n,B=choose(r,k)*v+choose(s,k+2)*u;
 if(u*v<I||u*v-I>B)throw Error("bonferroni");bonf++;
 }
 for(const p of [2,3,5,7,11])for(let u=0;u<4;u++)for(let v=0;v<4;v++){
 const a=Number(u>=2),b=Number(v>=2),c=Number(u>=1&&v>=1);
 if(a+b+c-Number(u>=2&&v>=1)-Number(u>=1&&v>=2)!==Number(u+v>=2))throw Error("square filter");quadratic++;
 }
 return {windows,cases,odd,quartets,patternChecks,witnesses,tailChecks,bonf,quadratic};
}
console.log(JSON.stringify(run()));
