"use strict";
function run(){
 const primes=[2,3,5,7,11,13,17], size=1<<primes.length;
 const pop=m=>{let k=0;for(;m;m&=m-1)k++;return k};
 const prod=Array.from({length:size},(_,m)=>primes.reduce((a,p,i)=>m&(1<<i)?a*p:a,1));
 const abs=x=>x<0n?-x:x;
 const check=(v,msg)=>{if(!v)throw Error(msg)};
 const stats={windows:0,configurations:0,crossingWitnesses:0,truncation:0,unionBounds:0,weightedBounds:0,dualityChecks:0,rankinChecks:0};
 for(let n=20;n<=140;n+=3){
  stats.windows++;const X=n*n,H=2*n+1;
  const rows=[];
  for(let t=X+1;t<X+H;t++){
   let mask=0;primes.forEach((p,i)=>{if(t%p===0)mask|=1<<i});
   let v=t,fac=[],sf=true;
   for(let p=2;p*p<=v;p++)if(v%p===0){let e=0;while(v%p===0){v/=p;e++}fac.push(p);if(e>1)sf=false}
   if(v>1)fac.push(v);
   let A=0n;
   if(sf){let tot=fac.reduce((a,p)=>a+BigInt(p%13+1),0n);
    for(let m=0;m<(1<<fac.length);m++){let d=1,w=0n;fac.forEach((p,i)=>{if(m&(1<<i)){d*=p;w+=BigInt(p%13+1)}});if(d<=n)A+=BigInt(pop(m)%2?-1:1)*(tot-2n*w)}
   }
   const W=BigInt(t-X)**2n*BigInt(X+H-t)**2n;
   rows.push({t,mask,omega:fac.length,mass:W*A,sf});
  }
  for(const R of [20,40,100,250])for(const k of [1,2,3,4]){
   stats.configurations++;
   let nProd=0,nCount=0;
   for(const r of rows){
    if(prod[r.mask]>R){
     nProd++;let d=1;
     for(let i=0;i<primes.length;i++)if(r.mask&(1<<i)){d*=primes[i];if(d*17>R)break}
     check(r.t%d===0&&d*17>R&&d<=R,"crossing");stats.crossingWitnesses++;
    }else if(pop(r.mask)>k)nCount++;
   }
   let uProd=0,uCount=0,rankin=0,tail=0;
   for(let m=1;m<size;m++){
    const d=prod[m];const count=Math.floor((X+H-1)/d)-Math.floor(X/d);
    if(d*17>R&&d<=R){uProd+=count;tail+=1/d}
    if(pop(m)===k&&d<=R)uCount+=count;
   }
   check(nProd<=uProd&&nCount<=uCount,"union");stats.unionBounds+=2;
   for(const theta of [0.25,0.5,1]){
    rankin=(R/17)**(-theta)*primes.reduce((a,p)=>a*(1+p**(theta-1)),1);
    check(tail<=rankin+1e-12,"Rankin");stats.rankinChecks++;
   }
   const M=Array(size).fill(0n),B=Array(size).fill(0n);
   for(const r of rows){M[r.mask]+=r.mass;for(let m=r.mask;;m=(m-1)&r.mask){B[m]+=r.mass;if(!m)break}}
   for(const F of [Array.from({length:size},(_,m)=>BigInt((m*17+pop(m)*3)%3-1)),M.map((v,m)=>m===0?0n:v<0n?-1n:v>0n?1n:0n)]){
    const c=F.slice();for(let i=0;i<primes.length;i++)for(let m=0;m<size;m++)if(m&(1<<i))c[m]-=c[m^(1<<i)];
    let agg=0n,err=0n,bound=0n,margin=0n;
    for(const r of rows){
     let g=0n;for(let m=r.mask;;m=(m-1)&r.mask){if(prod[m]<=R&&pop(m)<=k)g+=c[m];if(!m)break}
     const e=abs(F[r.mask]-g);
     if(prod[r.mask]<=R&&pop(r.mask)<=k)check(e===0n,"exact on good");
     check(e<=2n*3n**BigInt(pop(r.mask)),"pointwise error");
     stats.truncation++;
     agg+=r.mass*(g-F[0]);err+=r.mass*(F[r.mask]-g);
     if(prod[r.mask]>R||pop(r.mask)>k)bound+=abs(r.mass)*2n*3n**BigInt(pop(r.mask));
    }
    for(let m=1;m<size;m++)if(prod[m]<=R&&pop(m)<=k){check(abs(c[m])<=2n**BigInt(pop(m)),"coefficient");margin+=c[m]*B[m]}
    check(agg===margin&&abs(err)<=bound,"weighted");stats.weightedBounds++;
    if(F[0]===0n&&F.every((v,m)=>m===0||v*M[m]===abs(M[m]))){
     check(agg+err===M.slice(1).reduce((a,v)=>a+abs(v),0n),"duality");stats.dualityChecks++;
    }
   }
  }
 }
 return stats;
}
console.log(JSON.stringify(run()));
