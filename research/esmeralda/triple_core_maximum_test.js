function run(){
let triples=0,checks=0,balanced=0,arith=0,arithPositive=0,unbalanced=0,rightChecks=0;
for(let u=1;u<=45;u++)for(let v=u;v<=45;v++)for(let w=v;w<=45;w++){
 const terms=[];
 for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let k=-1;k<=1;k++)terms.push([Math.abs(i*u+j*v+k*w),(-1)**((i===0)+(j===0)+(k===0))]);
 const xs=[...new Set([0,w,...terms.map(t=>t[0])])];
 let best=-Infinity;
 for(const x of xs){
  const D=-terms.reduce((s,[a,c])=>s+c*Math.max(0,a-x),0);
  if(D>2*Math.max(0,2*u-w))throw Error("upper");
  if(x>=w && (D>0)!==(2*(x-w)<u+v-w && x-w<2*u-w))throw Error("right support");
  best=Math.max(best,D);checks++;
 }
 if(best!==2*Math.max(0,2*u-w))throw Error("maximum");
 triples++;if(w<2*u)balanced++;
}
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
const next=x=>{let n=Math.max(2,Math.ceil(x));while(!prime(n))n++;return n};
function expA(factors){
 const N=factors.reduce((z,[p,h])=>z*BigInt(p)**BigInt(h),1n);let num=1n,den=1n;
 function walk(i,d,sign){if(i===factors.length){if(d*d<N){if(sign===1){num*=N;den*=d*d}else{num*=d*d;den*=N}}return}
  const [p,h]=factors[i];let e=1n;for(let k=0;k<=h;k++,e*=BigInt(p))walk(i+1,d*e,sign*(-1)**k);
 }
 walk(0,1n,1);return [num,den];
}
const ps=[2,3,5,7,11,13,17,19,23,29,31,37];
for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++)for(let k=j+1;k<ps.length;k++){
 const r=ps[i],s=ps[j],t=ps[k],a=r*s*t,p=next(a+1);
 for(const ratio of [2,r*r,t*t-1,t*t,t*t+1,Math.floor((t*t+Math.min(a,r**4))/2),a,r**4]){
  const q=next(Math.max(p+1,p*ratio));
  const [n1,d1]=expA([[r,2],[s,2],[t,2],[p,1],[q,1]]);
  const [n2,d2]=expA([[p,1],[q,1]]);
  const N=n1*d2,D=d1*n2;
  if(N*BigInt(t)**4n>D*BigInt(r)**8n && N>D)throw Error("arithmetic bound");
  if(t>=r*r){unbalanced++;if(N>D)throw Error("unbalanced")}
  if(BigInt(q)>=BigInt(p)*BigInt(t)**2n){
    const expected=BigInt(q)<BigInt(p)*BigInt(Math.min(a,r**4));
    if((N>D)!==expected)throw Error("arith right support");rightChecks++;
  }
  if(N>D)arithPositive++;arith++;
 }
}
return {triples,checks,balanced,arith,arithPositive,unbalanced,rightChecks};
}
console.log(JSON.stringify(run(),null,2));
