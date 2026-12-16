"use strict";
function run(){
const U=2n**20n, c=U/4n, scale=10n**15n,step=U/512n,ceil=(a,b)=>(a+b-1n)/b,pos=a=>a>0n?a:0n,min=(...a)=>a.reduce((x,y)=>x<y?x:y),max=(...a)=>a.reduce((x,y)=>x>y?x:y);
const ck=(v,s)=>{if(!v)throw Error(s)};
const gam=z=>{let a=0n,b=1n;for(let r=4n;r<=9n;r++){const p=(r+1n)*z-2n*U,q=16n*U*((1n<<r)-1n);if(p*b>a*q){a=p;b=q}}return [a,b]};
let old=0n,upper=0n,boxes=0,zero=0;
for(let x=c;x<U-2n*c;x+=step)for(let y=c;x+y<U-c;y+=step){
 const wmax=U-x-y-c;
 for(let w=0n;w<wmax;){
 const hi=min(wmax,w===0n?U/65536n:w+(w+9n)/10n);
 const zlo=max(c,U-x-y-2n*step-hi);
 const [a,b,C]=[x,y,zlo].sort((a,b)=>a<b?-1:a>b?1:0),[g,h]=gam(C);
 ck(g>0n,"gamma");
 const num=scale*2n*h*step*step*(hi-w),den=5n*b*C*(w*h+2n*U*g);
 old+=ceil(num,den);
 const M=pos(min(3n*a,U-2n*w,2n*U-w-3n*C));
 upper+=ceil(num*M,den*3n*a);
 if(M===0n)zero++;
 boxes++;w=hi;
 }}
let synthetic=0,witnesses=0,strict=0;
for(let a=1;a<=12;a++)for(let b=a;b<=12;b++)for(let c=b;c<=12;c++)for(let d=c;d<=12;d++)for(let e=d;e<=12;e++)for(let f=e;f<=12;f++){
 const v=[a,b,c,d,e,f],L=v.reduce((s,x)=>s+x,0);if(2*(e+f)>L)continue;
 let A=0,S=[];
 for(let m=0;m<64;m++){const l=v.filter((_,j)=>(m>>j)&1),s=l.reduce((r,x)=>r+x,0);A+=(-1)**l.length*Math.max(0,L-2*s);if(l.length===3&&2*s<=L)S.push(l)}
 for(const l of S){const s=l.reduce((r,x)=>r+x,0),w=L-2*s;
 const J=L+2*s-l.reduce((sum,x)=>sum+Math.abs(3*L-6*(s-x)-2*(L-s)),0);
 const K=Math.max(0,Math.min(12*l[0],2*L-4*w,4*L-2*w-12*l[2]));
 ck(Math.max(0,A)<=Math.max(0,J),"Jensen");ck(Math.max(0,J)===K,"formula");
 if(K<12*l[0])strict++;witnesses++;
 }synthetic++;
}
let physical=0,physicalWitnesses=0,positive=0,seed=175;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
const primes=[11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n,83n,89n,97n];
for(let i=0;i<1000;i++){
 const p=[],pool=primes.slice();for(let j=0;j<6;j++)p.push(pool.splice(rand()%pool.length,1)[0]);p.sort((a,b)=>a<b?-1:1);
 const t=p.reduce((a,b)=>a*b,1n);
 if((p[4]*p[5])**2n>t)continue;
 let num=1n,den=1n,S=[];
 for(let m=0;m<64;m++){
 const l=p.filter((_,j)=>(m>>j)&1),d=l.reduce((a,b)=>a*b,1n);
 if(d*d<t){if(l.length%2===0){num*=t;den*=d*d}else{num*=d*d;den*=t}
 if(l.length===3)S.push([l[0],l[2],d]);}
 }
 ck(S.length===10,"physical count");if(num>den)positive++;
 for(const [a,C,d] of S){
 if(num>den){ck(num<=den*a**12n,"min");ck(num*t*t<=den*d**8n,"sum");ck(num*C**12n<=den*t*t*d**4n,"max")}
 physicalWitnesses++;
 }
 physical++;
}
ck(upper<384000000000000n&&old>upper,"certificate");
return {old:String(old),upper:String(upper),scale:String(scale),boxes,zero,synthetic,witnesses,strict,physical,physicalWitnesses,positive}
}
console.log(JSON.stringify(run()));
