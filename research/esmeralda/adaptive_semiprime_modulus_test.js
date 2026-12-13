function run(){
 const maxN=240, lim=(maxN+1)**2, spf=new Int32Array(lim+1);
 for(let i=2;i<=lim;i++)if(!spf[i])for(let j=i;j<=lim;j+=i)if(!spf[j])spf[j]=i;
 function fac(x){const f=[];while(x>1){let p=spf[x],e=0;while(x%p===0){x/=p;e++}f.push([p,e])}return f}
 function gcd(x,y){while(y){[x,y]=[y,x%y]}return x}
 function assert(b){if(!b)throw Error("assertion failed")}
 let windows=0,terms=0,squarefree=0,repeated=0,negative=0,filters=0,pairChecks=0,unionChecks=0,ratioChecks=0,primorialChecks=0;
 for(let n=20;n<=maxN;n+=2){
  windows++;let X=n*n,B=(n+1)**2,H=B-X,rows=[];
  for(let t=X+1;t<B;t++){
   const f=fac(t),odd=f.filter(([p,e])=>e%2).map(([p])=>p);if(odd.length!==2)continue;
   const [p,q]=odd;let a=1,da=1;for(const [r,e] of f){a*=r**Math.floor(e/2);da*=2*Math.floor(e/2)+1}
   assert(a*a*p*q===t&&p<q&&p<=n&&q>n/a);terms++;
   let num=1n,den=1n;
   for(let d=1;d<=n;d++)if(t%d===0){let lambda=fac(d).reduce((v,[r,e])=>v*(e%2?-1:1),1);let d2=BigInt(d*d),tt=BigInt(t);if(lambda===1){num*=tt;den*=d2}else{num*=d2;den*=tt}}
   const bound=BigInt(p)**BigInt(2*da);assert(num<=den*bound&&den<=num*bound);ratioChecks++;
   if(a===1){assert(num===den*BigInt(p*p)&&q>n);squarefree++}else repeated++;
   if(num<den)negative++;
   let w=30n*BigInt(t-X)**2n*BigInt(B-t)**2n;
   rows.push({t,a,p,q,w});
  }
  const sf=rows.filter(r=>r.a===1);
  for(const p of new Set(sf.map(r=>r.p))){assert(sf.filter(r=>r.p===p).length<=Math.floor(H/p)+1);pairChecks++}
  for(const q of new Set(sf.map(r=>r.q))){assert(sf.filter(r=>r.q===q).length<=Math.floor(H/q)+1);pairChecks++}
  const base=sf.reduce((s,r)=>s+r.w*BigInt(1+r.p%17),0n);
  let primorial=1,z=1;for(let p=2;p<=n;p++)if(spf[p]===p){if(primorial*p>n*n)break;primorial*=p;z=p}
  const lost=Q=>sf.filter(r=>gcd(r.t,Q)>1).reduce((s,r)=>s+r.w*BigInt(1+r.p%17),0n);
  let lostStar=lost(primorial);
  for(const Q of [...Array.from({length:100},(_,i)=>i+1),210,2310,30030,primorial,n*n]){
   filters++;
   let keep=0n,lp=0n,lq=0n,both=0n,extra=0n;
   for(const r of sf){let v=r.w*BigInt(1+r.p%17),bp=Q%r.p===0,bq=Q%r.q===0;if(!bp&&!bq)keep+=v;if(bp)lp+=v;if(bq)lq+=v;if(bp&&bq)both+=v;if((bp&&r.p>z)||(bq&&r.q>z))extra+=v}
   assert(base-keep===lp+lq-both&&base-keep===lost(Q));unionChecks++;
   assert(lost(Q)-lostStar<=extra);primorialChecks++;
  }
 }
 return {windows,terms,squarefree,repeated,negative,filters,pairChecks,unionChecks,ratioChecks,primorialChecks};
}
console.log(JSON.stringify(run()));
