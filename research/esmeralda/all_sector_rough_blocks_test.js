function run(){
 const assert=(x,msg)=>{if(!x)throw Error(msg)};
 const pop=x=>{let k=0;while(x){x&=x-1;k++}return k};
 const pos=x=>Math.max(0,x);
 let state=96091;const rand=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n};
 const primes=n=>{const s=new Uint8Array(n+1),a=[];for(let p=2;p<=n;p++)if(!s[p]){a.push(p);if(p*p<=n)for(let j=p*p;j<=n;j+=p)s[j]=1}return a};
 let vectors=0,weightTerms=0,partitions=0,areaChecks=0,physical=0,physicalTerms=0,physicalPartitions=0,layerChecks=0,windows=0,windowIntegers=0,windowComposites=0,windowWitnesses=0,aggregateChecks=0,exactFloorCases=0,roughPairCases=0;
 for(let r=4;r<=12;r+=2)for(let j=0;j<180;j++){
   const w=Array.from({length:r},()=>1+rand(40)).sort((a,b)=>a-b),T=w.reduce((s,a)=>s+a,0),a=w[0],b=w[1],d=a+b;let A=0,B=0,C=0;
   for(let s=0;s<(1<<r);s++){let x=0;for(let i=0;i<r;i++)if(s>>i&1)x+=w[i];A+=(-1)**pop(s)*pos(T-2*x);weightTerms++}
   for(let s=0;s<(1<<(r-2));s++){let x=0;for(let i=0;i<r-2;i++)if(s>>i&1)x+=w[i+2];const tau=Math.max(0,Math.min(2*a,d-Math.abs(T-d-2*x)));B+=(-1)**pop(s)*tau;C+=tau;partitions++}
   assert(A===B&&Math.abs(A)<=C,"integer identity/triangle");
   // Exact area in units of one half: breakpoints -a-b, a-b, b-a, a+b.
   const xs=[-d,a-b,b-a,d],ys=[0,2*a,2*a,0];let twiceArea=0;
   for(let i=0;i<3;i++)twiceArea+=(xs[i+1]-xs[i])*(ys[i+1]+ys[i]);
   assert(twiceArea===8*a*b,"trapezoid area");
   let twiceBand=0;for(let k=0;k<2*a;k++)twiceBand+=2*d-2*k-1;
   assert(twiceBand===4*a*b,"layer integral in log U");
   areaChecks+=2;vectors++;
 }
 const ps=primes(1600);
 function physicalTest(p){
   const r=p.length,P=BigInt(p[0]),Q=BigInt(p[1]),d=P*Q,t=p.reduce((s,v)=>s*BigInt(v),1n);
   let ex=Array(r).fill(0);
   for(let mask=0;mask<(1<<r);mask++){let v=1n;for(let i=0;i<r;i++)if(mask>>i&1)v*=BigInt(p[i]);if(v*v<t){let sign=(-1)**pop(mask);for(let i=0;i<r;i++)ex[i]+=sign*(mask>>i&1?-1:1)}physicalTerms++}
   let an=1n,ad=1n;for(let i=0;i<r;i++)if(ex[i]>0)an*=BigInt(p[i])**BigInt(ex[i]);else ad*=BigInt(p[i])**BigInt(-ex[i]);
   let sn=1n,sd=1n,tn=1n,td=1n;
   for(let mask=0;mask<(1<<(r-2));mask++){
     let U=1n;for(let i=0;i<r-2;i++)if(mask>>i&1)U*=BigInt(p[i+2]);let V=t/(d*U);
     let num=d*(U<V?U:V),den=U<V?V:U;
     if(num<den){num=1n;den=1n}if(num>P*P*den){num=P*P;den=1n}
     if(pop(mask)%2===0){sn*=num;sd*=den}else{sn*=den;sd*=num}
     tn*=num;td*=den;
     assert((num>den)===(U*U*d*d>t&&U*U<t),"strict band");
     const k=1n+BigInt(rand(Math.min(p[0]*p[0],1000000)));
     assert((num>k*den)===(k<P*P&&U*U*d*d>k*t&&k*U*U<t),"exact level-set");
     physicalPartitions++;layerChecks++;
   }
   assert(an*sd===ad*sn,"physical signed product");
   assert((an>ad?an:ad)*td<=(an>ad?ad:an)*tn,"physical triangle");physical++;
 }
 for(let r=4;r<=10;r+=2)for(let j=0;j<60;j++){const s=new Set();while(s.size<r)s.add(ps[rand(ps.length)]);physicalTest([...s].sort((a,b)=>a-b))}
 for(let r=4;r<=12;r+=2)physicalTest(ps.slice(0,r));
 // In small windows, exact bijection of physical partitions to ordered pairs.
 for(const n of [80,120,180,250,400,600,900,1300,1800,2500]){
   const X=n*n,H=2*n+1,N=n+1;let found=new Set(),anchors=new Map();
   for(let t=X+1;t<X+H;t++){
     windowIntegers++;let a=t,p=[],sf=true;
     for(let k=2;k*k<=a;k++)if(a%k===0){a/=k;p.push(k);if(a%k===0){sf=false;break}}if(!sf)continue;if(a>1)p.push(a);
     if(p.length<4||p.length%2||p[1]>31)continue;windowComposites++;
     let d=p[0]*p[1],q=p[1];anchors.set(d,q);
     for(let mask=0;mask<(1<<(p.length-2));mask++){
       let u=1;for(let i=0;i<p.length-2;i++)if(mask>>i&1)u*=p[i+2];let v=t/(d*u);
       if(BigInt(u)**2n*BigInt(d)**2n<=BigInt(t)||BigInt(u)**2n>=BigInt(t))continue;
       const key=[d,u,v].join(":");assert(!found.has(key),"injective physical partitions");found.add(key);windowWitnesses++;
     }
   }
   let relaxed=new Set();
   const pp=primes(31);
   for(const [d,q] of anchors){
     for(let u=Math.floor(n/d)+1;u<=N;u++){
       if(pp.some(p=>p<=q&&u%p===0))continue;
       for(let v=Math.floor(X/(d*u))+1;d*u*v<X+H;v++){
         if(pp.some(p=>p<=q&&v%p===0))continue;
         relaxed.add([d,u,v].join(":"));
       }
     }
   }
   for(const key of found){assert(relaxed.has(key),"window relaxed cover");aggregateChecks++}
   windows++;
 }
 // Floor identities on integer bands and rough-product sieve indicator.
 for(let j=0;j<300;j++){
   const n=25+rand(200),X=n*n,H=2*n+1,d=2+rand(20),l1=1+rand(9),l2=1+rand(9),R=Math.floor(n/d)+rand(4),B=n-rand(5),Y1=X+rand(H),Y2=Y1+rand(X+H-Y1+1);
   let F=0,C=0;
   for(let u=R+1;u<=B;u++)if(u%l1===0){
     F+=Math.floor(Y2/(d*u*l2))-Math.floor(Y1/(d*u*l2));
     for(let v=l2;d*u*v<=Y2;v+=l2)if(d*u*v>Y1)C++;
   }
   assert(F===C,"exact floors");exactFloorCases++;
   const u=1+rand(1000),v=1+rand(1000),p=[2,3,5,7,11][rand(5)],I=Number(u%p===0),J=Number(v%p===0);
   assert(Number(u*v%p===0)===I+J-I*J,"rough product inclusion");roughPairCases++;
 }
 return {vectors,weightTerms,partitions,areaChecks,physical,physicalTerms,physicalPartitions,layerChecks,windows,windowIntegers,windowComposites,windowWitnesses,aggregateChecks,exactFloorCases,roughPairCases};
}
console.log(JSON.stringify(run(),null,2));
