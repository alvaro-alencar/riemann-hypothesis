const run = ()=>{
 const ck=(x,m)=>{if(!x)throw Error(m)},phi=s=>s<=.5?1-3*s**3:(1-s)**2*(2+s);
 let poly=0,real=0,synthetic=0,repeated=0,phase=0,envelope=0,integrals=0,maxError=0;
 for(let e=0;e<=40;e++){const h=e>>1,D=new Map(),add=(j,v)=>D.set(j,(D.get(j)||0)+v);if(e%2)for(let j=0;j<=h;j++){add(2*h-4*j+1,1);add(2*h-4*j-1,-1)}else for(let j=0;j<=2*h;j++)add(2*h-2*j,j%2?-1:1);for(let j=-e-1;j<=e+1;j++){let ex=Math.abs(j)<=e&&(e-j)%2===0?((e-j)/2%2?-1:1):0;ck((D.get(j)||0)===ex,"Laurent");poly++}}
 function test(a,e,physical){
 const r=e.filter(x=>x%2).length,h=e.map(x=>x>>1),D=h.reduce((s,x)=>s*(2*x+1),1),m=h.reduce((s,x,i)=>s*(e[i]%2?x+1:1),1),ell=h.reduce((s,x,i)=>s+x*a[i],0),sg=r%4===2?-1:1;
 ck(r>=2&&r%2===0&&e.reduce((s,x,i)=>s+x*a[i],0)<=3+1e-12,"input");
 function v(u){let P=sg,B=sg,R=1,F=1,G=1;for(let i=0;i<e.length;i++){let x=u*a[i],j=h[i],q=e[i],odd=q%2,loc=0,rat=0;for(let l=0;l<=q;l++)loc+=(l%2?-1:1)*(odd?Math.sin((q-2*l)*x):Math.cos((q-2*l)*x));if(odd){B*=2*Math.sin(x);for(let l=0;l<=j;l++)rat+=Math.cos((2*j-4*l)*x)}else rat=loc;P*=loc;R*=rat;F*=(q+1)*(odd?2*Math.min(1,u*q*a[i]):1);G*=(q+1)*(odd?2*Math.min(3,q*a[i]):1)}return {P,B,R,F,G}}
 for(const u of [0,.0001,.1,.5,1,2,4,16,64]){const {P,B,R,F,G}=v(u),tol=1e-10*Math.max(1,D,Math.abs(P),Math.abs(B*R));maxError=Math.max(maxError,Math.abs(P-B*R));ck(Math.abs(P-B*R)<=tol,"phase");phase++;ck(Math.abs(R)<=D+tol,"ratio");ck(Math.abs(R-m)<=2*D*(u*ell)**2+tol,"quadratic");ck(Math.abs(P)<=F/2**r+tol,"tilt");if(u<=1)ck(Math.abs(P)<=u**r*G/2**r+tol,"low");envelope+=u<=1?4:3}
 if((physical&&repeated%19===0&&ell>0)||!physical)for(const T of [1,4,16]){let vabs=0,bound=0,raw=0,core=0;for(let j=0;j<128;j++){const u=T*(j+.5)/128,{P,B}=v(u),w=phi(u/T)*T/128/u**2;raw+=w*P;core+=w*m*B;vabs+=w*Math.abs(P-m*B);bound+=w*2*D*(u*ell)**2*Math.abs(B)}ck(Math.abs(raw-core)<=vabs+1e-8*Math.max(1,vabs),"integral triangle");ck(vabs<=bound+1e-8*Math.max(1,bound),"integral bound");integrals++}
 real+=+physical;synthetic+=+!physical;repeated+=+(ell>0)}
 for(let r=2;r<=20;r+=2)for(let j=0;j<8;j++){const e=Array.from({length:r+j%3},(_,i)=>i<r?1+2*((i+j)%3):2+2*(i%3)),a=e.map((_,i)=>1+(11*i+7*j+3*i*j)%29),M=e.reduce((s,x,i)=>s+x*a[i],0);test(a.map(x=>2*x/M),e,false)}
 for(const n of [32,64,128,256,512,1024])for(let t=n*n+1;t<(n+1)**2;t++){let z=t,a=[],e=[];for(let p=2;p*p<=z;p++)if(z%p===0){let j=0;while(z%p===0){z/=p;j++}a.push(Math.log(p)/Math.log(n));e.push(j)}if(z>1){a.push(Math.log(z)/Math.log(n));e.push(1)}const r=e.filter(x=>x%2).length;if(r>=2&&r%2===0)test(a,e,true)}
 return {poly,real,synthetic,repeated,phase,envelope,integrals,maxError};
};
console.log(JSON.stringify(run(),null,2));
