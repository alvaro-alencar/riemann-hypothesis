function run(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const limit=2048**2-1,spf=new Int32Array(limit+1);
 for(let p=2;p<=limit;p++)if(!spf[p]){spf[p]=p;if(p*p<=limit)for(let j=p*p;j<=limit;j+=p)if(!spf[j])spf[j]=p}
 const factor=t=>{const p=[];while(t>1){const f=spf[t];p.push(f);t/=f}return p};
 let tripleChecks=0,exactChecks=0,coverageChecks=0;
 function exactCover(f,X){
   const B=BigInt(X), active=f.filter(p=>BigInt(p)**5n>B);
   const lhs=active.reduce((a,p)=>a*BigInt(p)**5n,1n);
   assert(lhs>B**BigInt(active.length+2),"exact dual cover");tripleChecks++;
 }
 // Rational upper bound for log(8192/3125), using atanh series.
 const u=5067n,v=11317n,scale=10n**18n,m=16;
 const ceil=(a,b)=>(a+b-1n)/b;
 let lo=0n,hi=0n;
 for(let j=0;j<m;j++){
   const k=BigInt(2*j+1),a=2n*scale*u**k,b=k*v**k;
   lo+=a/b;hi+=ceil(a,b);
 }
 const k=BigInt(2*m+1);
 hi+=ceil(2n*scale*u**k*v*v,k*v**k*(v*v-u*u));
 assert(hi*1000n<964n*scale,"log < .964");exactChecks++;
 assert(lo*1000n>963n*scale,"log > .963");exactChecks++;
 const rows=[];
 for(const N of [128,256,512,1024]){
   const X=N*N,LX=Math.log(X);let C=0,dual=0,loc=0,refined=0,old=0,trip=0,semis=0,windows=0,ratioLess=0,maxRatio=0;
   for(let n=N;n<2*N;n++){
     const x=n*n,H=2*n+1,ln=Math.log(x),w=t=>{const v=(t-x)/H;return 30*v*v*(1-v)**2};
     const y=(p,L)=>Math.max(0,(5*Math.log(p)/L-1)/2);
     const V=new Map(),T=[];let c=0,d=0,dloc=0;
     for(let t=x+1;t<x+H;t++){
       const f=factor(t),a=w(t);
       if(f.length===1)c+=a;
       else if(f.length===2&&f[0]<f[1]){
         const p=f[0];assert(p<=n&&f[1]>n,"semiprime geometry");coverageChecks++;
         V.set(p,(V.get(p)||0)+a);d+=2*a*y(p,LX);dloc+=2*a*y(p,ln);semis++;
       }else if(f.length===3&&f[0]<f[1]&&f[1]<f[2]&&f[2]<=n){
         assert(f[0]*f[1]>n,"balanced geometry");coverageChecks++;
         exactCover(f,X);exactCover(f,x);
         T.push([f,a]);trip++;
       }
     }
     const verts=new Set();let edgeMass=0;
     for(const [f,a] of T)if(f.every(p=>V.has(p))){edgeMass+=a;for(const p of f)verts.add(p)}
     let vertexMass=0,rd=0;
     for(const p of verts){vertexMass+=V.get(p);rd+=2*V.get(p)*y(p,ln)}
     const oldU=2*Math.min(edgeMass,vertexMass/3),newU=Math.min(oldU,rd);
     if(c>0){if(newU<c)ratioLess++;maxRatio=Math.max(maxRatio,newU/c)}
     C+=c;dual+=d;loc+=dloc;old+=oldU;refined+=newU;windows++;
   }
   rows.push({N,windows,C,semis,trip,dualRatio:dual/C,localRatio:loc/C,oldRatio:old/C,refinedRatio:refined/C,ratioLess,maxRatio});
 }
 return {tripleChecks,exactChecks,coverageChecks,logLower:lo.toString(),logUpper:hi.toString(),scale:scale.toString(),rows};
}
console.log(JSON.stringify(run(),null,2));
