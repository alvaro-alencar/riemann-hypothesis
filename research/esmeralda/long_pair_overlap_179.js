// Etapa 179: integracao exata por partes lineares; execute node long_pair_overlap_179.js
function run(){
const tau=(a,b,x)=>Math.max(0,Math.min(2*a,a+b-Math.abs(x)));
const K=(a,b,c,d,g)=>2*(tau(a,b,d-c-g)+tau(a,b,d-c+g)-tau(a,b,c+d-g));
function direct(v){const L=v.reduce((s,x)=>s+x,0);let A=0;for(let m=0;m<64;m++){let s=0,k=0;for(let i=0;i<6;i++)if(m>>i&1){s+=v[i];k++}A+=(k%2?-1:1)*Math.max(0,L-2*s)}return A}
let quartets=0,identity=0,strict=0,separated=0,rootChecks=0;
for(let a=1;a<=24;a++)for(let b=a;b<=24;b++)for(let c=b;c<=24;c++)for(let d=c;d<=24;d++){
 quartets++; const h=d-c,j=c+d,u=2*Math.max(0,a+b-c),v=2*Math.max(0,a+b-d);
 const points=new Set([0,j+a+b]);for(const z of [h,-h,j])for(const w of [-(a+b),-(b-a),0,b-a,a+b])if(z+w>=0)points.add(z+w);
 const xs=[...points].sort((x,y)=>x-y);let signed=0,pos72=0;
 for(let i=1;i<xs.length;i++){const x=xs[i-1],y=xs[i],p=K(a,b,c,d,x),q=K(a,b,c,d,y);signed+=(y-x)*(p+q);
 let z0=6*x,z1=6*y,k0=p,k1=q;
 if(p*q<0){const root=6*x-6*p*(y-x)/(q-p);if(!Number.isInteger(root))throw Error("root");rootChecks++;if(p>0){z1=root;k1=0}else{z0=root;k0=0}}
 pos72+=6*(z1-z0)*(Math.max(0,k0)+Math.max(0,k1));}
 const overlap6=u>=2*v?1.5*u*u:3*(u*u+v*v)-(u+v)**2;
 if(signed!==0||pos72!==576*a*b-24*overlap6)throw Error(JSON.stringify({a,b,c,d,pos72,overlap6,signed}));
 if(u>0)strict++;else separated++;
 for(const g of xs){const e=a+b+c+d,f=e+g;if(direct([a,b,c,d,e,f])!==K(a,b,c,d,g))throw Error("identity");identity++}
}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true}
function next(n){while(!prime(n))n++;return n}
const primes=Array.from({length:98},(_,i)=>i+2).filter(prime);
const mul=(x,y)=>[x[0]*y[0],x[1]*y[1]];
const cmp=(x,y)=>x[0]*y[1]-x[1]*y[0];
const div=(x,y)=>[x[0]*y[1],x[1]*y[0]];
const one=[1n,1n];
function etau(a,b,z){if(cmp(z,one)<0n)z=[z[1],z[0]];const w=div([a*b,1n],z);return cmp(w,one)<=0n?one:cmp(w,[a*a,1n])>=0n?[a*a,1n]:w}
let physical=0,physicalPositive=0,physicalNegative=0;
for(let i=0;i<100;i++){
 const ps=[...new Set([i%10,10+(i*3)%5,15+(i*7)%5,20+(i*11)%5])].map(j=>primes[j]);
 const ee=next(10000+13*i);
 for(const target of [ee+1,Math.ceil(ee*ps[3]/ps[2]),ee*ps[2]*ps[3],2*ee*ps[0]*ps[1]*ps[3]]){
 const ff=next(Math.max(ee+1,target)),v=[...ps,ee,ff].map(BigInt),[a,b,c,d,e,f]=v,t=v.reduce((x,y)=>x*y,1n);
 if(e*f<a*b*c*d)throw Error("long pair");
 let exact=one;
 for(let m=0;m<64;m++){let w=1n,k=0;for(let j=0;j<6;j++)if(m>>j&1){w*=v[j];k++}if(w*w<t){const r=[t,w*w];exact=k%2?div(exact,r):mul(exact,r)}}
 const r=div(mul(etau(a,b,[d*e,c*f]),etau(a,b,[d*f,c*e])),etau(a,b,[c*d*e,f]));
 if(cmp(exact,mul(r,r))!==0n)throw Error("physical");
 physical++;if(cmp(exact,one)>0n)physicalPositive++;if(cmp(exact,one)<0n)physicalNegative++;
 }}
return {quartets,identity,strict,separated,rootChecks,physical,physicalPositive,physicalNegative};
}
console.log(JSON.stringify(run()));
