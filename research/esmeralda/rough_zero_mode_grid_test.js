function run(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 let seed=71237;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 let rows=0,cells=0,multiplicities=0,maxChecks=0,layerChecks=0;
 for(let N of [50,97,151,300,601,1000])for(let d of [6,15,35,77])for(let U of [Math.ceil(N/d),Math.ceil(N/2),N,2*N]){
  let D=d*U;if(D<N)continue;
  for(let M of [1,3,Math.floor(Math.sqrt(N))])for(let K of [1,3,7]){
   const h=Math.max(1,Math.ceil(4*N*M/(D*K))),maps=Array.from({length:K},()=>new Map());
   for(let j=N;j<=2*N-M;j++){
    const lo=Math.floor(j*j/D),hi=Math.floor((j+M)**2/D);
    assert(hi<=lo+K*h,"coverage");rows++;
    let a=Array.from({length:K*h},()=>rnd(3)-1),s=0,low=0,high=0;
    for(let v of a){s+=v;low=Math.min(low,s);high=Math.max(high,s)}
    let b=0;
    for(let k=0;k<K;k++){
     let t=0;for(let i=k*h;i<(k+1)*h;i++)t+=a[i];b+=Math.abs(t);
     let start=lo+k*h;maps[k].set(start,1+(maps[k].get(start)||0));cells++;
    }
    assert(high-low<=b+2*h,"maximal grid");maxChecks++;
    for(let z=0;z<3;z++){
     let x=rnd(a.length+1),y=rnd(a.length+1);if(x>y)[x,y]=[y,x];
     let sum=0;for(let i=x;i<y;i++)sum+=a[i];
     assert(Math.abs(sum)<=b+2*h,"subinterval");layerChecks++;
    }
   }
   for(let m of maps)for(let v of m.values()){assert(v<=1+Math.floor(D/(2*N)),"multiplicity");multiplicities++}
  }
 }
 return {rows,cells,multiplicities,maxChecks,layerChecks};
}
console.log(JSON.stringify(run(),null,2));
