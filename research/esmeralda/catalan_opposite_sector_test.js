/* Esmeralda 88: independent subset enumeration; no analytic-limit test. */
const run = ()=>{
 const C=(n,k)=>{let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r};
 const assert=(b,msg)=>{if(!b)throw Error(msg)};
 let stats={weightVectors:0,balanced:0,opposite:0,nearOpposite:0,sharp:0,centralTerms:0,marginChecks:0,physicalVectors:0,physicalBalanced:0,physicalNearOpposite:0,physicalMarginChecks:0,physicalDivisorTerms:0};
 let seed=94871;const rand=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%n};
 function weights(w,sharp=false){
  w=[...w].sort((a,b)=>a-b);let m=w.length/2,a=w[0],T=w.reduce((x,y)=>x+y,0),E=T-2*m*a,R=E-(w.at(-1)-a),cat=C(2*m-2,m-1)/m,B=C(2*m,m)/2,sig=(-1)**(m-1);
  let A=0,M=0;
  for(let mask=0;mask<2**w.length;mask++){let k=0,v=T;for(let i=0;i<w.length;i++)if(mask>>i&1){k++;v-=2*w[i]}let v0=Math.max(0,v);A+=(-1)**k*v0;if(k===m){M+=v0;stats.centralTerms++}}
  stats.weightVectors++;let opp=Math.max(0,-sig*A),gap=(m-1)*T-m*(2*m-1)*a;
  if(opp>0)stats.opposite++;
  if(T<=2*(m+1)*a){stats.balanced++;assert(A===sig*(cat*T-M),"central identity");assert(M<=B*E-m*cat*R,"coarse concentration");assert(opp<=cat*Math.max(0,2*gap-m*R),"coarse opposite");if(E>=2*R)assert(M===B*E-2*m*cat*R,"exact dominant excess")}
  if(gap<=0)assert(opp===0,"sign boundary");
  if(sharp){assert(opp===2*cat*gap&&opp>0,"sharp");stats.sharp++}
  if(gap>0&&m*gap<=(m-1)*a&&opp>0){
   stats.nearOpposite++;assert(E>=2*R,"near dominance");assert(opp===cat*(2*gap-2*m*R),"exact near coefficient");
   for(let mask=0;mask<2**(2*m-2);mask++){let h=a,k=0;for(let i=0;i<2*m-2;i++)if(mask>>i&1){k++;h+=w[i+1]}if(k!==m-1)continue;stats.marginChecks++;assert(2*h+a<=T,"margin");assert(opp<=2*cat*(gap-m*(h-m*a)),"selected bound")}
  }
 }
 for(let m=3;m<=6;m++){let w=[];function rec(lo){if(w.length===2*m){weights(w);return}for(let v=lo;v<=6;v++){w.push(v);rec(v);w.pop()}}rec(1);
  for(let i=0;i<1000;i++){let a=20+rand(81),w=[a];for(let j=1;j<2*m-1;j++)w.push(a+rand(1+Math.floor(a/4)));w.push(a+Math.floor(m*a/(m-1))+rand(1+Math.floor(a/2))-Math.floor(a/4));weights(w)}
  for(let a=2*(m-1)*m;a<=20*(m-1)*m;a+=2*(m-1)*m){let e=m*a/(m-1);for(let j=1;j<=Math.floor(a/m);j++)weights([...Array(2*m-1).fill(a),a+e+j],true)}
 }
 const isPrime=n=>{if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true};
 const nextPrime=n=>{while(!isPrime(n))n++;return n};
 const pow=(x,y)=>x**BigInt(y);
 function physical(p){
  p=p.map(BigInt);let m=p.length/2,a=p[0],t=p.reduce((x,y)=>x*y,1n),cat=C(2*m-2,m-1)/m,sign=(-1)**(m-1),A=Array(p.length).fill(0),M=Array(p.length).fill(0);
  for(let mask=0;mask<2**p.length;mask++){let d=1n,k=0;for(let i=0;i<p.length;i++)if(mask>>i&1){d*=p[i];k++}if(d*d>=t)continue;stats.physicalDivisorTerms++;for(let i=0;i<p.length;i++){let e=(mask>>i&1)?-1:1;A[i]+=(-1)**k*e;if(k===m)M[i]+=e}}
  const ratio=v=>{let n=1n,d=1n;for(let i=0;i<v.length;i++)if(v[i]>0)n*=pow(p[i],v[i]);else if(v[i]<0)d*=pow(p[i],-v[i]);return [n,d]};
  let [num,den]=ratio(A.map(x=>-sign*x)),opp=num>den;
  stats.physicalVectors++;
  if(t<=pow(a,2*(m+1))){stats.physicalBalanced++;assert(A.every((x,i)=>x===sign*(cat-M[i])),"physical central identity")}
  let q=pow(t,m-1),r=pow(a,m*(2*m-1));
  if(q<=r)assert(!opp,"physical sign");
  if(opp&&q>r&&pow(q,m)<=pow(r,m)*pow(a,m-1)){
   stats.physicalNearOpposite++;let small=p.slice(0,-1).reduce((x,y)=>x*y,1n);
   assert(p.at(-1)*pow(a,2*m-2)>=small,"physical dominance");
   assert(num*pow(r,2*cat)*pow(small,2*m*cat)===den*pow(q,2*cat)*pow(a,(2*m-1)*2*m*cat),"physical exact coefficient");
   for(let mask=0;mask<2**(2*m-2);mask++){let h=a,k=0;for(let i=0;i<2*m-2;i++)if(mask>>i&1){h*=p[i+1];k++}if(k!==m-1)continue;stats.physicalMarginChecks++;assert(h*h*a<=t,"physical margin");assert(num*pow(r,2*cat)*pow(h,2*m*cat)<=den*pow(q,2*cat)*pow(a,2*m*m*cat),"physical selected bound")}
  }
 }
 for(let m=3;m<=5;m++)for(let j=0;j<20;j++){
  let y=1000+500*j,p=[nextPrime(y)];for(let k=1;k<2*m-1;k++)p.push(nextPrime(p.at(-1)+1));
  // Floating point selects candidates only; all certificate comparisons use BigInt.
  let lg=p.reduce((x,y)=>x+Math.log(y),0),target=m*(2*m-1)/(m-1)*Math.log(p[0])-lg;
  for(let shift of [-.03,.015,.04,.075,.12]){let last=nextPrime(Math.ceil(Math.exp(target+shift*Math.log(p[0])/m)));physical([...p,last])}
 }
 return stats;
};
console.log(JSON.stringify(run()));
