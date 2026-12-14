const run=()=>{
const check=(x,m)=>{if(!x)throw Error(m)};
const theta=.5,T=2,phi0=s=>s<=.5?1-3*s**3:(1-s)**2*(2+s);
function loc(a,e,u){let v=0;for(let j=0;j<=e;j++)v+=(j%2?-1:1)*(e%2?Math.sin(u*(e-2*j)*a):Math.cos(u*(e-2*j)*a));return v;}
function phase(a,e,u){let v=1,r=0;for(let i=0;i<a.length;i++){v*=loc(a[i],e[i],u);r+=e[i]%2;}return r%4===2?-v:v;}
function test(a,e,physical){const r=e.filter(x=>x%2).length;check(r>=2&&r%2===0,"parity");const M=e.reduce((s,x,i)=>s+x*a[i],0);check(M<=3+1e-12,"total");let f=e.reduce((s,x,i)=>s*(x+1)*(x%2?Math.sqrt(x*a[i]):1),1);let g=e.reduce((s,x,i)=>s*(x+1)*(x%2?T*x*a[i]:1),1);
for(const u of [.001,.05,.2,.5,1,2]){const p=phase(a,e,u),b=f*(u*Math.sqrt(3/r))**r;check(Math.abs(p)<=b+1e-10*Math.max(1,b),"tail");check(Math.abs(p)<=g*(u/T)**2+1e-10*Math.max(1,g),"small frequency");envelopes+=2;
if(e.reduce((s,x)=>s*(x+1),1)<=512){let terms=[[0,1]];for(let i=0;i<a.length;i++){let z=[];for(const [v,l] of terms)for(let j=0;j<=e[i];j++)z.push([v+(e[i]-2*j)*a[i],l*(j%2?-1:1)]);terms=z;}let q=terms.reduce((s,[v,l])=>s+l*Math.cos(u*v),0);check(Math.abs(p-q)<1e-8,"phase");phaseChecks++;}}
let b=T*Math.sqrt(3/r);if(b<=1){let sum=0,N=256;for(let j=1;j<=N;j++){const u=T*(j-.5)/N;sum+=phi0(u/T)*Math.abs(phase(a,e,u))/(u*u)*T/N;}let bound=f*b**r/(T*(r-1));check(sum<=bound+1e-10*Math.max(1,bound),"integral");integrals++;}vectors++;repeated+=+(e.some(x=>x>1));real+=+physical;}
let vectors=0,repeated=0,real=0,envelopes=0,phaseChecks=0,integrals=0;
for(let r=2;r<=24;r+=2)for(let j=0;j<12;j++){const e=Array.from({length:r+(j%3)},(_,i)=>i<r?1+2*((i+j)%3===0):2);const w=e.map((_,i)=>1+((13*i+17*j+7*i*j)%31));const M=e.reduce((s,x,i)=>s+x*w[i],0);test(w.map(x=>2*x/M),e,false);}
for(const n of [32,64,128,256,512,1024])for(let t=n*n+1;t<(n+1)**2;t++){let z=t,a=[],e=[];for(let p=2;p*p<=z;p++)if(z%p===0){let j=0;while(z%p===0){z/=p;j++;}a.push(Math.log(p)/Math.log(n));e.push(j);}if(z>1){a.push(Math.log(z)/Math.log(n));e.push(1);}const r=e.filter(x=>x%2).length;if(r>=2&&r%2===0)test(a,e,true);}
let injected=0,interior=0;
for(const N of [32,64,128]){const seen=new Set();for(let t=N*N|1;t<2*N*N;t+=2){let z=t,r=0,sf=true;for(let p=3;p*p<=z;p+=2)if(z%p===0){z/=p;r++;if(z%p===0){sf=false;break;}}if(!sf)continue;if(z>1)r++;let m=r%2?2*t:t;check(m>=N*N&&m<4*N*N&&!seen.has(m),"injection");seen.add(m);let n=Math.floor(Math.sqrt(m)),v=(m-n*n)/(2*n+1);check(v>0&&v<1,"window");injected++;if(v>=.01&&v<=.99)interior++;}}
return {vectors,repeated,real,envelopes,phaseChecks,integrals,injected,interior};};
console.log(JSON.stringify(run(),null,2));
