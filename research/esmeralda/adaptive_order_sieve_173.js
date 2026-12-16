"use strict";
function run(){
 const U=2n**20n, step=U/256n,c=U/4n,scale=10n**15n;
 const ceil=(a,b)=>(a+b-1n)/b;
 const gam=z=>{let a=0n,b=1n,r0=0n;for(let r=4n;r<=9n;r++){const p=(r+1n)*z-2n*U,q=16n*U*((1n<<r)-1n);if(p*b>a*q){a=p;b=q;r0=r}}return [a,b,r0]};
 let total=0n, boxes=0,budgets=0;
 const ck=(v,s)=>{if(!v)throw Error(s)};
 // gamma >0, gamma<1/50, e2 limiting identity; scaled exact grid.
 for(let z=c;z<=U/2n;z+=step){
  const [a,b,r]=gam(z),B=4n*((1n<<r)-1n);
  ck(a>0n&&50n*a<b,"gamma range");
  ck(4n*U*B*a===b*((r+1n)*z-2n*U),"gamma identity");
  for(let s=z+2n*c;s<=U;s+=step){
   // delta=gamma/4; sigma=(1-s)/2+3gamma/4, k=7gamma/4.
   const den=4n*U*b, sig=2n*(U-s)*b+3n*a*U,k=7n*a*U;
   const e1=s*4n*b-k+2n*sig;
   const e2=s*4n*b*B+(2n*U-s)*4n*b-2n*(r+1n)*z*b+k+(2n*B-2n)*sig;
   const e3=(2n*s-z)*2n*b+2n*sig;
   ck(e1===den-a*U&&e2===den*B-(2n*B-1n)*a*U,"error identities");
   ck(e1<den&&e2<den*B&&e3<den&&sig>0n&&4n*sig<den,"error or level");
   ck((2n*z+3n*s)*4n*b+6n*sig<6n*den,"GR domain");
   budgets++;
  }
 }
 for(let x=c;x<U-2n*c;x+=step)for(let y=c;x+y<U-c;y+=step){
  const wmax=U-x-y-c;
  for(let w=0n;w<wmax;){
   const W=(w===0n?U/65536n:w+((w+9n)/10n));const hi=W<wmax?W:wmax;
   const z=U-x-y-2n*step-hi;const [a,b]=gam(z>c?z:c);
   ck(a>0n,"gamma");
   // Integral: (1/5)*step²*(hi-w)/U³ /[(x/U)(y/U)(w/(2U)+a/b)].
   total+=ceil(scale*2n*b*step*step*(hi-w),5n*x*y*(w*b+2n*U*a));
   boxes++;w=hi;
  }
 }
 // 85 lower: decreasing integrand 6 log((1-2u)/u)/u, log t >=2(t-1)/(t+1).
 let lower=0n,N=1000n;for(let i=1n;i<=N;i++){const a=3n*N+i,b=12n*N;
 lower+=scale*12n*(b-3n*a)*b/(12n*N*a*(b-a));}
 ck(total*1000n<596n*scale&&lower*1000n>624n*scale,"comparison");
 return {budgets,boxes,upperNumerator:String(total),lowerNumerator:String(lower),scale:String(scale)};
}
console.log(JSON.stringify(run()));
