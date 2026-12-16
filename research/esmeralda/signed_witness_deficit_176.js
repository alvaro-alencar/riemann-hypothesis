"use strict";
function run(){
 const U=2n**20n,c=U/4n,scale=10n**15n,step=U/512n,ceil=(a,b)=>(a+b-1n)/b,pos=a=>a>0n?a:0n,min=(...a)=>a.reduce((x,y)=>x<y?x:y),max=(...a)=>a.reduce((x,y)=>x>y?x:y),ck=(v,s)=>{if(!v)throw Error(s)};
 const gam=z=>{let a=0n,b=1n;for(let r=4n;r<=9n;r++){const p=(r+1n)*z-2n*U,q=16n*U*((1n<<r)-1n);if(p*b>a*q){a=p;b=q}}return [a,b]};
 let old=0n,upper=0n,boxes=0;
 for(let x=c;x<U-2n*c;x+=step)for(let y=c;x+y<U-c;y+=step){const wmax=U-x-y-c;for(let w=0n;w<wmax;){const hi=min(wmax,w===0n?U/65536n:w+(w+9n)/10n);
 const zlo=max(c,U-x-y-2n*step-hi),zhi=U-x-y-w;
 const [a,b,C]=[x,y,zlo].sort((a,b)=>a<b?-1:a>b?1:0),[g,h]=gam(C);
 const au=min(x+step,y+step,zhi),num=scale*2n*h*step*step*(hi-w),den=5n*b*C*(w*h+2n*U*g);
 const M=pos(min(3n*a,U-2n*w,2n*U-w-3n*C)),B=U-5n*hi,ad=B>=0n?au:a;
 ck(g>0n&&au>=a,"box");
 old+=ceil(num*M,den*3n*a);
 upper+=ceil(num*pos(3n*M*ad-2n*B*a),den*3n*a*ad);
 boxes++;w=hi;}}
 let synthetic=0,witnesses=0,positive=0,strict=0;
 for(let a=1;a<=12;a++)for(let b=a;b<=12;b++)for(let c=b;c<=12;c++)for(let d=c;d<=12;d++)for(let e=d;e<=12;e++)for(let f=e;f<=12;f++){
 const v=[a,b,c,d,e,f],L=v.reduce((s,x)=>s+x,0);if(2*(e+f)>L)continue;
 let A=0,S=[];
 for(let m=0;m<64;m++){const l=v.filter((_,j)=>(m>>j)&1),s=l.reduce((r,x)=>r+x,0);A+=(-1)**l.length*Math.max(0,L-2*s);
 if(l.length===3&&(2*s<L||(2*s===L&&m<32)))S.push(l)}
 ck(S.length===10,"tie");
 let Dsum=0,Ksum=0,Jsum=0;
 for(const l of S){const s=l.reduce((r,x)=>r+x,0),D=L-2*s;
 const J=Math.min(12*l[0],2*L-4*D,4*L-2*D-12*l[2]);
 ck(A<=J,"Jensen");Dsum+=D;
 Jsum+=Math.max(0,J);Ksum+=Math.max(0,3*Math.max(0,J)-4*L+20*D);witnesses++;
 }
 ck(A===2*L-Dsum&&10*Math.max(0,A)<=Ksum,"aggregate");
 if(A>0)positive++;if(Ksum<Jsum)strict++;synthetic++;
 }
 const primes=[11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n,83n,89n,97n];
 let seed=176,physical=0,physicalWitnesses=0;
 const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 for(let i=0;i<1000;i++){
 const p=[],pool=primes.slice();for(let j=0;j<6;j++)p.push(pool.splice(rand()%pool.length,1)[0]);p.sort((a,b)=>a<b?-1:1);
 const t=p.reduce((a,b)=>a*b,1n);if((p[4]*p[5])**2n>t)continue;
 let num=1n,den=1n,S=[];
 for(let m=0;m<64;m++){const l=p.filter((_,j)=>(m>>j)&1),d=l.reduce((a,b)=>a*b,1n);
 if(d*d<t){if(l.length%2===0){num*=t;den*=d*d}else{num*=d*d;den*=t}if(l.length===3)S.push([l[0],l[2],d]);}}
 ck(S.length===10,"physical count");
 let N=1n,D=1n;
 for(const [a,z,d] of S){
 // exp(J_+) = max(1,min(a^12,d^8/t^2,t^2*d^4/z^12)).
 let [j,k]=[[a**12n,1n],[d**8n,t*t],[t*t*d**4n,z**12n]].reduce((v,w)=>v[0]*w[1]<=w[0]*v[1]?v:w);
 if(j<k){j=1n;k=1n}
 // exp(3J_+-4L+20D) = j^3 t^16/(k^3 d^40).
 const v=j**3n*t**16n,w=k**3n*d**40n;
 if(v>w){N*=v;D*=w}physicalWitnesses++;
 }
 ck(num<=den||N*den**10n>=D*num**10n,"physical aggregate");physical++;
 }
 ck(old===383522177644703n&&upper===318506521074144n,"certificate");
 return {old:String(old),upper:String(upper),scale:String(scale),boxes,synthetic,witnesses,positive,strict,physical,physicalWitnesses}
}
console.log(JSON.stringify(run()));
