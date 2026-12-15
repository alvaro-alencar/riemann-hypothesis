// Esmeralda 150: exact witness and Euler identities; finite numerical diagnostic.
function run(){
 const limit=300000, spf=new Int32Array(limit+1);
 for(let p=2;p<=limit;p++)if(!spf[p])for(let j=p;j<=limit;j+=p)if(!spf[j])spf[j]=p;
 const primes=[];for(let p=2;p<=limit;p++)if(spf[p]===p)primes.push(p);
 const check=(b)=>{if(!b)throw Error("assertion failed")};
 let sf=0,witnesses=0,ordered=0,euler=0,cs=0;
 for(let t=2;t<=limit;t++){
  let m=t,ps=[],ok=true;
  while(m>1){let p=spf[m];m/=p;if(m%p===0){ok=false;break}ps.push(p)}
  if(!ok||ps.length<4||ps.length%2)continue; sf++;
  for(let Y of [7,13,31,73])for(let T of [100,1000,10000]){
   let small=ps.filter(p=>p<=Y),d=small.reduce((a,b)=>a*b,1);
   if(d<=T)continue;
   let f=1;for(let p of small){f*=p;if(f*Y>T)break}
   check(f*Y>T&&f<=T&&t%f===0);witnesses++;
   if(small.length>=2){let [p,q,...rest]=small;check(rest.every(r=>r>q)&&p*q*rest.reduce((a,b)=>a*b,1)===d);ordered++}
  }
 }
 // exact common denominator for sum of 2^omega(m)/m over all subsets
 for(let i=0;i<40;i++)for(let k=0;k<=10;k++){
  let a=primes.slice(i,i+k).map(BigInt),den=a.reduce((x,y)=>x*y,1n),sum=0n;
  for(let mask=0;mask<(1<<k);mask++){let d=1n,w=1n;for(let j=0;j<k;j++)if(mask&(1<<j)){d*=a[j];w*=2n}sum+=w*(den/d)}
  check(sum===a.reduce((x,y)=>x*(y+2n),1n));euler++;
 }
 // Cauchy-Schwarz for integer proxy weights on actual square windows
 for(let n=20;n<=400;n++){
  let H=2*n+1,count=0,sum=0n,moment=0n;
  for(let t=n*n+1;t<(n+1)*(n+1);t++){
   let m=t,d=1,w=1n;
   while(m>1){let p=spf[m],a=0;while(m%p===0){m/=p;a++}w*=BigInt(a+1);if(p<=31)d*=p}
   moment+=w*w;if(d>100){count++;sum+=w}
  }
  check(sum*sum<=BigInt(count)*moment&&count<=H);cs++;
 }
 // Finite prime sum only, not a test of an asymptotic or E_Q.
 let diagnostic=[];
 for(let z of [10,30,100,300,500]){
  let Z=z*z,acc=0,s=0;
  for(let q of primes){if(q<=z)continue;if(q>Z)break;let l=Math.log(q);s+=2*acc/(q*l);acc+=l/q}
  diagnostic.push([z,+s.toFixed(8)]);
 }
 return {limit,sf,witnesses,ordered,euler,cs,diagnostic,target:2*(Math.log(2)-0.5)}
}
console.log(JSON.stringify(run()));
