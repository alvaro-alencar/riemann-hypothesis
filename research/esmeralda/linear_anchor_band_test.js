function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const limit=1000000, spf=new Int32Array(limit+1), ps=[];
 for(let i=2;i<=limit;i++){if(!spf[i]){spf[i]=i;ps.push(i)}for(const p of ps){if(p>spf[i]||i*p>limit)break;spf[i*p]=p}}
 const factors=t=>{const f=[];while(t>1){const p=spf[t];let e=0;do{t/=p;e++}while(t>1&&spf[t]===p);f.push([p,e])}return f};
 const abs=x=>x<0n?-x:x;
 const proxy=p=>BigInt(p.toString(2).length);
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 const masks=[1,2,6,30,210,2310,30030,510510];
 let cases=0,repeat=0,maskChecks=0,divisorChecks=0,bandChecks=0,projectionChecks=0;
 let maxRel=0;
 for(let n=50;n<1000;n+=13){
  const H=2*n+1, X=n*n, data=[];
  for(let t=X+1;t<X+H;t++){
   const f=factors(t), b=f.filter(x=>x[1]%2).map(x=>x[0]);
   if(b.length<2||b.length%2)continue;
   let a=1,logt=0n;for(const [p,e] of f){a*=p**Math.floor(e/2);logt+=BigInt(e)*proxy(p)}
   let A=0n;
   function dfs(i,d,s,ld){if(i===f.length){if(d<=n)A+=s*(logt-2n*ld);divisorChecks++;return}const [p,e]=f[i];for(let j=0;j<=e;j++)dfs(i+1,d*p**j,j%2?-s:s,ld+BigInt(j)*proxy(p))}
   dfs(0,1,1n,0n);
   const v=BigInt(t-X), W=30n*v*v*(BigInt(H)-v)**2n;
   data.push({t,a,p:b[0],q:b[1],w:A*W});cases++;if(a>1)repeat++;
  }
  for(let k=0;k<masks.length;k++){
   const Q=masks[k],z=k?ps[k-1]:1;
   const by=new Map(), via=new Map(), sf=new Map(), allsf=new Map();
   const put=(m,key,w)=>m.set(key,(m.get(key)||0n)+w);
   for(const d of data){
    const ok=gcd(d.t,Q)===1, model=d.p>z&&gcd(d.a,Q)===1;
    assert(ok===model,"primorial mask");maskChecks++;
    const key=d.p+","+d.q;
    if(ok)put(by,key,d.w);
    if(model)put(via,key,d.w);
    if(d.a===1){put(allsf,key,d.w);if(ok)put(sf,key,d.w)}
   }
   for(const [k,w] of by){assert(w===via.get(k),"anchor projection");projectionChecks++}
   for(const [k,w] of allsf){const p=Number(k.split(",")[0]);assert((sf.get(k)||0n)===(p>z?w:0n),"sf projection");projectionChecks++}
   for(const [lo,hi] of [[1,3],[2,7],[3,11],[7,31],[11,97],[1,97]]){
    let left=0n,right=0n;
    for(const [key,w] of by){const p=Number(key.split(",")[0]);if(p>lo&&p<=hi)left+=abs(w)}
    for(const [key,w] of via){const p=Number(key.split(",")[0]);if(p>lo&&p<=hi)right+=abs(w)}
    assert(left===right,"band");bandChecks++;
   }
  }
 }
 let shellChecks=0,weightedChecks=0,prefixChecks=0;const rows=[];
 const pref=[0];for(const p of ps)pref.push(pref.at(-1)+Math.log(p)/p);
 const upper=x=>{let a=0,b=ps.length;while(a<b){let m=(a+b)>>1;if(ps[m]<=x)a=m+1;else b=m}return a};
 for(const L of [8,12,16,20,24,32,40]){
  const beta=.3,b=.4, jmax=Math.floor(Math.log2(beta*L/Math.log(2)));
  const Y=Math.exp(beta*L);assert(Y<=limit,"test range");
  let massMax=0,S=0,B=0;
  for(let j=0;j<=jmax;j++){
   const hi=beta*L/2**j,lo=hi/2;
   let M=0,U=0;
   for(let i=upper(Math.exp(lo));i<upper(Math.exp(hi));i++){
    const q=ps[i],x=L/Math.log(q);M+=1/q;U+=x*Math.exp(-b*x)/q;
   }
   const envelope=2**(j+1)/beta*Math.exp(-b*2**j/beta);
   assert(U<=M*envelope+1e-12,"shell");shellChecks++;S+=U;B+=envelope;massMax=Math.max(massMax,M);
  }
  assert(S<=massMax*B+1e-12,"sum shells");shellChecks++;
  const list=[];
  for(const [lo,hi] of [[1,2],[1,5],[2,7],[3,17],[5,31],[10,100]]){
   const a=upper(lo),z=upper(hi),P=pref[z]-pref[a];
   let direct=0,fast=0;
   for(let i=0;i<upper(Y);i++){
    const q=ps[i],x=L/Math.log(q),e=Math.exp(-b*x)/(q*Math.log(q));
    let inner=0;for(let j=a;j<Math.min(i,z);j++)inner+=Math.log(ps[j])/ps[j];
    const cp=pref[Math.max(a,Math.min(i,z))]-pref[a];
    assert(Math.abs(inner-cp)<1e-11,"prefix");prefixChecks++;
    direct+=e*inner;fast+=e*cp;
   }
   assert(Math.abs(direct-fast)<1e-11,"weighted sum");
   assert(direct<=P*S/L+1e-11,"linear bound");weightedChecks++;
   if(P>0)maxRel=Math.max(maxRel,direct*L/P);
   list.push({lo,hi,normalized:P?direct*L/P:0});
  }
  rows.push({L,S,envelope:massMax*B,ratios:list.map(x=>x.normalized)});
 }
 return {cases,repeat,maskChecks,divisorChecks,projectionChecks,bandChecks,shellChecks,weightedChecks,prefixChecks,maxRel,rows};
}
console.log(JSON.stringify(run(),null,2));
