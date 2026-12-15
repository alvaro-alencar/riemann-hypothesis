'use strict';
function run(){
  const ck=(x)=>{if(!x)throw Error("assertion failed")};
  const L=6000, mu=new Int32Array(L+1), lam=new Int32Array(L+1), sp=new Int32Array(L+1);
  mu[1]=lam[1]=1;
  for(let i=2;i<=L;i++){if(!sp[i])for(let j=i;j<=L;j+=i)if(!sp[j])sp[j]=i;const p=sp[i],m=i/p;lam[i]=-lam[m];mu[i]=m%p===0?0:-mu[m]}
  const divs=Array.from({length:L+1},()=>[]);
  for(let i=1;i<=L;i++)for(let j=i;j<=L;j+=i)divs[j].push(i);
  let counts={vaughan:0,squareConvolution:0,derivative:0,floor:0,intervals:0,zeroResidue:0,exponentChecks:0};
  for(let m=1;m<=L;m++){let v=0;for(let a=1;a*a<=m;a++)if(m%(a*a)===0)v+=mu[m/(a*a)];ck(v===lam[m]);counts.squareConvolution++;
    for(const W of [1,2,3,7,17,31]){let low=0,high=0;for(const d of divs[m])for(const e of divs[m/d]){if(d<=W&&e<=W)low+=mu[d]*mu[e];if(d>W&&e>W)high+=mu[d]*mu[e]}ck(2*(m<=W?mu[m]:0)-low+high===mu[m]);counts.vaughan++}
  }
  for(let x=1n;x<=80n;x++)for(let r=1n;r<=x;r++){let y=x+r;let num=2n*(y**3n-x**3n),den=x**3n*y**3n;ck(num*y**4n>=6n*r*den&&num*x**4n<=6n*r*den);counts.derivative++}
  for(let n=20;n<=140;n+=3)for(const d of [1,2,5,7])for(const l1 of [1,2,3])for(const l2 of [1,2,5]){
    let A=BigInt(n*n), B=A+BigInt(n+1), sum=0, direct=0;
    const lo=Math.max(1,Math.ceil(n/(d*l2))),hi=Math.floor(n/l2);
    for(let v=lo;v<=hi;v++){let D=BigInt(d*l1*l2*v), k=B/D-A/D;ck(k*D===B-A+A%D-B%D);if(A%D===0n||B%D===0n)counts.zeroResidue++;sum+=lam[l2*v]*Number(k);for(let u=Number(A/D)+1;BigInt(u)*D<=B;u++)direct+=lam[l2*v];counts.floor++}
    ck(sum===direct);counts.intervals++;
  }
  // All powers represented in units of 1/10000; multiply inequalities instead of rounding.
  for(const [eps,s,k,r,w] of [[200,200,200,1900,1000],[10,240,240,2000,1000]]){
    const M2=10000-eps-2*s, F=10000+k;
    const gain=Math.min(s,k,w/2,(3*M2-2*F-2*r)/16,(r-eps)/8);
    ck(2*r<M2&&M2-4*w>F-10000); // R<M and generous Type I bound checked below
    ck(2*(10000-eps-2*s-2*w)-F>=2*Math.min(s,k)); 
    ck(gain>=Math.min(s,k));counts.exponentChecks++;
  }
  return counts;
}
const a=run(),b=run();if(JSON.stringify(a)!==JSON.stringify(b))throw Error('nonreproducible');console.log(JSON.stringify(a));
