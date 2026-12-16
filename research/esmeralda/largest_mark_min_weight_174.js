"use strict";
function run(){
 const U=2n**20n,step=U/256n,c=U/4n,scale=10n**15n,ceil=(a,b)=>(a+b-1n)/b;
 const ck=(ok,msg)=>{if(!ok)throw Error(msg)};
 const gam=z=>{let a=0n,b=1n;for(let r=4n;r<=9n;r++){const p=(r+1n)*z-2n*U,q=16n*U*((1n<<r)-1n);if(p*b>a*q){a=p;b=q}}return [a,b]};
 let total=0n,boxes=0,synthetic=0,physical=0,masks=0;
 for(let x=c;x<U-2n*c;x+=step)for(let y=c;x+y<U-c;y+=step){
  const wmax=U-x-y-c;
  for(let w=0n;w<wmax;){
   const W=w===0n?U/65536n:w+(w+9n)/10n,hi=W<wmax?W:wmax;
   const z=U-x-y-2n*step-hi;
   const l=[x,y,z>c?z:c].sort((a,b)=>a<b?-1:a>b?1:0),[a,b]=gam(l[2]);
   ck(a>0n,"gamma");
   total+=ceil(scale*2n*b*step*step*(hi-w),5n*l[1]*l[2]*(w*b+2n*U*a));
   boxes++;w=hi;
  }
 }
 let seed=174;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 for(let i=0;i<1000;i++){
  const v=Array.from({length:6},()=>1+rand()%100),L0=v.reduce((a,b)=>a+b,0);
  if(L0%2===0)v[5]++;
  const L=v.reduce((a,b)=>a+b,0);let A=0,T=0,count=0;
  for(let mask=0;mask<64;mask++){
   const a=v.filter((_,j)=>(mask>>j)&1),s=a.reduce((x,y)=>x+y,0);
   if(2*s<L){A+=(-1)**a.length*(L-2*s);if(a.length===3){count++;T+=Math.min(...a)}}
   masks++;
  }
  ck(count===10&&Math.abs(A)<=12*Math.min(...v)&&5*Math.abs(A)<=6*T,"synthetic witness");
  synthetic++;
 }
 const primes=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n,83n,89n,97n];
 for(let i=0;i<300;i++){
  const pool=primes.slice(),p=[];for(let j=0;j<6;j++)p.push(pool.splice(rand()%pool.length,1)[0]);
  p.sort((a,b)=>a<b?-1:1);
  const t=p.reduce((a,b)=>a*b,1n);let num=1n,den=1n,T=1n,count=0;
  for(let mask=0;mask<64;mask++){
   const a=p.filter((_,j)=>(mask>>j)&1),d=a.reduce((x,y)=>x*y,1n);
   if(d*d<t){
    if(a.length%2===0){num*=t;den*=d*d}else{num*=d*d;den*=t}
    if(a.length===3){count++;T*=a[0];ck(a[2]>a[1]&&a[1]>a[0],"mark largest");}
   }
   masks++;
  }
  if(num<den)[num,den]=[den,num];
  ck(count===10&&num<=den*p[0]**12n&&num**5n<=den**5n*T**6n,"physical witness");
  physical++;
 }
 ck(total*1000n<411n*scale,"certificate");
 ck(total<595508680616361n,"improvement");
 return {boxes,upperNumerator:String(total),scale:String(scale),synthetic,physical,masks};
}
console.log(JSON.stringify(run()));
