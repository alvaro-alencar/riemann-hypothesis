function run(){
 const limit=500000,spf=new Int32Array(limit+1);
 for(let i=2;i<=limit;i++)if(!spf[i])for(let j=i;j<=limit;j+=i)if(!spf[j])spf[j]=i;
 function fac(t){const f=[];while(t>1){let p=spf[t],e=0;while(t%p===0){t/=p;e++}f.push([p,e])}return f}
 function divs(f){let d=[[1,1]];for(const [p,e] of f){const a=[];for(const [v,s] of d)for(let k=0;k<=e;k++)a.push([v*p**k,s*(-1)**k]);d=a}return d}
 function assert(ok,msg){if(!ok)throw Error(msg)}
 let out={repeated:0,compositeCore:0,primeDisjoint:0,primeOverlap:0,first:0,second:0,tail:0,quartets:0,densityChecks:0,markChecks:0};
 for(let t=2;t<=limit;t++){
  const f=fac(t),b=f.filter(([p,e])=>e%2).map(([p])=>p);
  if(b.length<4||b.length%2)continue;
  let a=f.reduce((v,[p,e])=>v*p**Math.floor(e/2),1);if(a===1)continue;out.repeated++;
  if(spf[a]!==a){out.compositeCore++;continue}
  if(!b.includes(a)){out.primeDisjoint++;continue}out.primeOverlap++;
  const [p,q]=b;
  out[a===p?'first':a===q?'second':'tail']++;
  const ds=divs(f);let N=1n,D=1n,M=1n,E=1n;
  for(const [d,s] of ds)if(d*d<t){const u=BigInt(t),v=BigInt(d)**2n;if(s===1){N*=u;D*=v}else{N*=v;D*=u}}
  for(const [U,s] of ds){
   const V=t/(p*q*U);if(!Number.isInteger(V))continue;
   let ok=true;for(const h of [p,q]){let v=U,k=0;while(v%h===0){v/=h;k++}if(k%2)ok=false}if(!ok)continue;
   const u=U%(a*a)===0?a:1,v=V%(a*a)===0?a:1;
   assert(u*v===a,'core '+t);
   const U1=U/(u*u),V1=V/(v*v);
   assert(U1*V1*p*q===b.reduce((x,y)=>x*y,1),'split '+t);
   if(a>q)assert(U1%a===0||V1%a===0,'tail incidence '+t);
   let h=BigInt(p*q*Math.min(U,V)),k=BigInt(Math.max(U,V));
   if(h<k)h=k;if(h>BigInt(p*p)*k)h=BigInt(p*p)*k;
   if(s===1){M*=h;E*=k}else{M*=k;E*=h}out.quartets++;
  }
  assert(N*E===D*M,'coefficient '+t);
 }
 for(const [e,r] of [[2,3],[6,5],[30,7],[6,11],[10,7]]){
  const m=e*r;let base=0,hit=0,left=0,right=0;
  for(let u=0;u<m;u++)for(let v=0;v<m;v++)if(u*v%e===0){base++;if(u%r===0)left++;if(v%r===0)right++;if(u*v%r===0)hit++}
  assert(left*r===base&&right*r===base&&hit*r*r===base*(2*r-1),'CRT');out.densityChecks+=3;
 }
 for(let c=1;c<=1000;c++)for(const p of [2,3,5,7])for(const q of [2,3,5,7])if(p*q*c<=limit){
  const d3=x=>fac(x).reduce((v,[r,e])=>v*(e+1)*(e+2)/2,1);
  assert(d3(p*q*c)<=9*d3(c),'mark');out.markChecks++;
 }
 assert(out.repeated===out.compositeCore+out.primeDisjoint+out.primeOverlap,'partition');
 return out;
}
console.log(JSON.stringify(run()));
