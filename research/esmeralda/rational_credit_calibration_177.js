"use strict";
function run(){
 const U=2n**20n,c=U/4n,scale=10n**15n,step=U/512n,ceil=(a,b)=>(a+b-1n)/b,pos=a=>a>0n?a:0n,min=(...a)=>a.reduce((x,y)=>x<y?x:y),max=(...a)=>a.reduce((x,y)=>x>y?x:y),ck=(v,s)=>{if(!v)throw Error(s)};
 const gam=z=>{let a=0n,b=1n;for(let r=4n;r<=9n;r++){const p=(r+1n)*z-2n*U,q=16n*U*((1n<<r)-1n);if(p*b>a*q){a=p;b=q}}return [a,b]};
 const params=[[3n,1n],[5n,1n],[41n,8n],[21n,4n],[11n,2n]];
 let sums=params.map(()=>0n),boxes=0;
 for(let x=c;x<U-2n*c;x+=step)for(let y=c;x+y<U-c;y+=step){const wmax=U-x-y-c;for(let w=0n;w<wmax;){const hi=min(wmax,w===0n?U/65536n:w+(w+9n)/10n);
 const zlo=max(c,U-x-y-2n*step-hi),zhi=U-x-y-w;
 const [a,b,C]=[x,y,zlo].sort((a,b)=>a<b?-1:a>b?1:0),[g,h]=gam(C);
 const au=min(x+step,y+step,zhi),num=scale*2n*h*step*step*(hi-w),den=5n*b*C*(w*h+2n*U*g);
 const M=pos(min(3n*a,U-2n*w,2n*U-w-3n*C)),B=U-5n*hi,ad=B>=0n?au:a;
 ck(g>0n&&au>=a,"box");
 for(let i=0;i<params.length;i++){const [p,q]=params[i];sums[i]+=ceil(num*pos(p*M*ad-(p-q)*B*a),den*3n*a*ad*q);}
 boxes++;w=hi;}}
 let synthetic=0,witnesses=0,positive=0;
 for(let a=1;a<=12;a++)for(let b=a;b<=12;b++)for(let c=b;c<=12;c++)for(let d=c;d<=12;d++)for(let e=d;e<=12;e++)for(let f=e;f<=12;f++){
 const v=[a,b,c,d,e,f],L=v.reduce((s,x)=>s+x,0);if(2*(e+f)>L)continue;
 let A=0,S=[];
 for(let m=0;m<64;m++){const l=v.filter((_,j)=>(m>>j)&1),s=l.reduce((r,x)=>r+x,0);A+=(-1)**l.length*Math.max(0,L-2*s);if(l.length===3&&(2*s<L||(2*s===L&&m<32)))S.push(l);}
 ck(S.length===10,"tie");
 let Dsum=0,K=params.map(()=>0n);
 for(const l of S){const s=l.reduce((r,x)=>r+x,0),D=L-2*s,J=Math.min(12*l[0],2*L-4*D,4*L-2*D-12*l[2]);
 ck(A<=J,"Jensen");Dsum+=D;
 for(let i=0;i<params.length;i++){const [p,q]=params[i];K[i]+=pos(p*BigInt(Math.max(0,J))-2n*(p-q)*BigInt(L-5*D));}witnesses++;}
 ck(A===2*L-Dsum,"identity");for(let i=0;i<params.length;i++)ck(K[i]>=10n*params[i][1]*BigInt(Math.max(0,A)),"aggregate");
 if(A>0)positive++;synthetic++;
 }
 ck(sums[0]===318506521074144n,"previous certificate");
 return {params:params.map(p=>p.map(String)),sums:sums.map(String),scale:String(scale),boxes,synthetic,witnesses,positive};
}
console.log(JSON.stringify(run()));
