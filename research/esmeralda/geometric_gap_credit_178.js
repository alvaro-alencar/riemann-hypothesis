"use strict";
function run(){
 const U=2n**20n,c=U/4n,scale=10n**15n,step=U/512n,ceil=(a,b)=>(a+b-1n)/b,pos=a=>a>0n?a:0n,min=(...a)=>a.reduce((x,y)=>x<y?x:y),max=(...a)=>a.reduce((x,y)=>x>y?x:y),ck=(v,s)=>{if(!v)throw Error(s)};
 function* comb(a,k,i=0,p=[]){if(k===0){yield p;return}for(let j=i;j<=a.length-k;j++)yield* comb(a,k-1,j+1,[...p,a[j]])}
 const T=[...comb([0,1,2,3,4,5],3)].filter(t=>t[0]===0),C=T.map(t=>[0,1,2,3,4,5].filter(j=>!t.includes(j)));
 const sum=a=>a.reduce((s,x)=>s+x,0),rows=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>+(i===j)));
 for(const t of T)rows.push(Array.from({length:5},(_,j)=>sum([0,1,2,3,4,5].filter(i=>i>j).map(i=>t.includes(i)?-1:1))));
 const det=a=>a.length===1?a[0][0]:sum(a[0].map((x,j)=>(j%2?-1:1)*x*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j)))));
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a); const rays=new Map();let trials=0;
 for(const r of comb(rows,4)){trials++;let v=Array.from({length:5},(_,j)=>(j%2?-1:1)*det(r.map(a=>a.filter((_,i)=>i!==j))));
 if(v.every(x=>x===0))continue;if(v.every(x=>x<=0))v=v.map(x=>-x);if(v.some(x=>x<0))continue;const g=v.reduce(gcd,0);v=v.map(x=>x/g);rays.set(v.join(","),v);}
 function data(v,t){const [x,y,z]=t.map(i=>v[i]),L=sum(v),D=L-2*(x+y+z),J=Math.min(12*x,2*L-4*D,4*L-2*D-12*z),credit=4*(y-x)+12*(z-y)-9*D;return {D,J,credit}}
 const short=(v,i)=>{const t=data(v,T[i]),r=data(v,C[i]);return t.D>0?[t]:t.D<0?[r]:[t,r]};
 let rayTable=[];for(const [key,u] of [...rays].sort((a,b)=>a[0].localeCompare(b[0]))){const v=[0];for(const g of u)v.push(v[v.length-1]+g);const s=sum(T.map((_,i)=>Math.max(...short(v,i).map(t=>t.credit))));ck(s<=0,"ray");rayTable.push([key,s]);}
 ck(trials===1365&&rays.size===10,"ray count");
 let synthetic=0,positive=0,ties=0,credits=0;
 for(let a=1;a<=12;a++)for(let b=a;b<=12;b++)for(let c=b;c<=12;c++)for(let d=c;d<=12;d++)for(let e=d;e<=12;e++)for(let f=e;f<=12;f++){
 const v=[a,b,c,d,e,f],L=sum(v);if(2*(e+f)>L)continue;let A=0;
 for(let m=0;m<64;m++){const l=v.filter((_,j)=>(m>>j)&1);A+=(-1)**l.length*Math.max(0,L-2*sum(l));}
 const S=T.map((_,i)=>short(v,i));const Dsum=sum(S.map(t=>t[0].D));ck(A===2*L-Dsum,"identity");
 ck(sum(S.map(t=>Math.max(...t.map(r=>r.credit))))<=0,"credit");let K=0;
 for(const t of S){ties+=+(t.length===2);credits+=t.length;for(const r of t)ck(A<=r.J,"Jensen");K+=Math.min(...t.map(r=>Math.max(0,164*Math.max(0,r.J)-264*(L-5*r.D)-24*r.credit)));}
 ck(K>=320*Math.max(0,A),"aggregate");synthetic++;positive+=+(A>0);}
 const gam=z=>{let a=0n,b=1n;for(let r=4n;r<=9n;r++){const p=(r+1n)*z-2n*U,q=16n*U*((1n<<r)-1n);if(p*b>a*q){a=p;b=q}}return [a,b]};
 const p=41n,q=8n,params=[0n,1n,2n,3n,4n,5n];let sums=params.map(()=>0n),boxes=0;
 for(let x=c;x<U-2n*c;x+=step)for(let y=c;x+y<U-c;y+=step){const wmax=U-x-y-c;for(let w=0n;w<wmax;){const hi=min(wmax,w===0n?U/65536n:w+(w+9n)/10n);
 const zlo=max(c,U-x-y-2n*step-hi),zhi=U-x-y-w;
 const [a,b,C]=[x,y,zlo].sort((a,b)=>a<b?-1:a>b?1:0),[g,h]=gam(C);
 const au=min(x+step,y+step,zhi),num=scale*2n*h*step*step*(hi-w),den=5n*b*C*(w*h+2n*U*g);
 const M=pos(min(3n*a,U-2n*w,2n*U-w-3n*C)),B=U-5n*hi,ad=B>=0n?au:a;
 const C0=20n*C+4n*a-8n*U-10n*hi,cd=C0>=0n?au:a;
 ck(g>0n&&au>=a,"box");
 for(let i=0;i<params.length;i++){const k=params[i];sums[i]+=ceil(num*pos(16n*cd*(p*M*ad-(p-q)*B*a)-q*k*C0*a*ad),den*48n*a*ad*q*cd);}
 boxes++;w=hi;}}
 ck(sums[0]===290801622550423n,"baseline");ck(sums[3]===286933305933165n,"candidate");
 return {trials,rayTable,synthetic,positive,ties,credits,params:params.map(String),sums:sums.map(String),scale:String(scale),boxes};
}
console.log(JSON.stringify(run()));
