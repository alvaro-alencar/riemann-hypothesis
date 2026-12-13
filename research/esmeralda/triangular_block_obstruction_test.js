function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const primes=[2,3,5,7,11,13,17,19,23,29,31];
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 const bin=(n,k)=>{if(k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x)};
 const fact=x=>{let z=x,p=[];for(let r=2;r*r<=z;r++){let e=0;while(z%r===0){e++;z/=r}if(e)p.push([r,e])}if(z>1)p.push([z,1]);return p};
 let residuePairs=0,crtChecks=0,bonferroniChecks=0,levelChecks=0,squareChecks=0,windows=0,integers=0,roughPairs=0,evenPairs=0,oddPairs=0,floorChecks=0,positiveLevels=0;
 for(let j=1;j<=4;j++){
   const ps=primes.slice(0,j),P=ps.reduce((a,b)=>a*b,1);
   let exact=0;const hit=Array(j+1).fill(0);
   for(let a=1;a<=P;a++)for(let b=1;b<=P;b++){
     let r=ps.filter(p=>a%p===0||b%p===0).length;hit[r]++;if(!r)exact++;residuePairs++;
   }
   const expected=ps.reduce((a,p)=>a*BigInt(p-1)**2n,1n);
   assert(BigInt(exact)===expected,"CRT product");crtChecks++;
   for(let k=0;k<=j;k++){
     let S=0;for(let r=0;r<=j;r++)for(let l=0;l<=k;l++)S+=hit[r]*(-1)**l*bin(r,l);
     assert(k%2?S<=exact:S>=exact,"Bonferroni CRT");bonferroniChecks++;
   }
 }
 const cut=[2,3,4,5,7,9,11,16,25,49,81];
 for(let n=60;n<=960;n+=30){
   let X=n*n,H=2*n+1,N=n+1;
   for(let t=X+1;t<X+H;t++){
     integers++;
     const f=fact(t);if(f.length<2||f[0][1]!==1||f[1][1]!==1)continue;
     const p=f[0][0],q=f[1][0];if(q>31)continue;
     const d=p*q,v0=t/d,T=BigInt(t),D=BigInt(d),P=BigInt(p),Q=BigInt(q),xb=BigInt(X),nb=BigInt(N*N);
     const w=30n*BigInt(t-X)**2n*BigInt(X+H-t)**2n;
     assert(w>0n,"window weight");
     for(let u=1;u*u<=v0;u++)if(v0%u===0){
       for(const [U,V] of (u*u===v0?[[u,u]]:[[u,v0/u],[v0/u,u]])){
         assert(primes.filter(r=>r<=q).every(r=>(U*V)%r!==0),"roughness");roughPairs++;
         const U2=BigInt(U)**2n,V2=BigInt(V)**2n;
         const square=f.some(([r,e])=>e>=2);
         const fu=fact(U),fv=fact(V);
         const bad=fu.some(([r,e])=>e>=2)||fv.some(([r,e])=>e>=2)||gcd(U,V)>1;
         assert(square===bad,"square defect union");squareChecks++;
         if(!square){if(f.length%2)oddPairs++;else evenPairs++}
         for(const k of cut){
           const K=BigInt(k);if(K>=P*P)continue;
           const exact=U2*D*D>T*K&&U2*K<T;
           const inner=U2*D*D>nb*K&&U2*K<xb;
           const outer=U2*D*D>xb*K&&U2*K<nb;
           assert((!inner||exact)&&(!exact||outer),"band sandwich");
           assert(exact===(D*BigInt(U)>BigInt(V)*K&&D*BigInt(V)>BigInt(U)*K),"rational level");
           levelChecks++;if(exact)positiveLevels++;
         }
       }
     }
   }
   windows++;
 }
 for(let n=80;n<400;n+=13)for(let d of [6,10,15,21,35])for(let l1 of [1,2,3,5])for(let l2 of [1,2,3,7]){
   const R=Math.floor(n/d),B=n+1,X=n*n,Y=(n+1)**2;
   let a=0,b=0;
   for(let u=R+1;u<=B;u++)if(u%l1===0){
     a+=Math.floor(Y/(d*u*l2))-Math.floor(X/(d*u*l2));
     for(let v=Math.floor(X/(d*u))+1;v<=Math.floor(Y/(d*u));v++)if(v%l2===0)b++;
   }
   assert(a===b,"floor count");floorChecks++;
 }
 // Finite diagnostic of the main sum, without extrapolating the asymptotic.
 const Z=100000, sieve=new Uint8Array(Z+1),ps=[];
 for(let i=2;i<=Z;i++)if(!sieve[i]){ps.push(i);if(i*i<=Z)for(let j=i*i;j<=Z;j+=i)sieve[j]=1}
 let prod=1,M=0,weightedPrefix=0;
 const diagnostics=[];
 for(const q of ps){prod*=1-1/q;M+=2*weightedPrefix*Math.log(q)/q*prod*prod;weightedPrefix+=Math.log(q)/q;if([97,997,9973,99991].includes(q))diagnostics.push({q,mainSum:M,normalized:M/Math.log(Math.log(q))})}
 return {residuePairs,crtChecks,bonferroniChecks,windows,integers,roughPairs,evenPairs,oddPairs,levelChecks,positiveLevels,squareChecks,floorChecks,diagnostics};
}
console.log(JSON.stringify(run(),null,2));
