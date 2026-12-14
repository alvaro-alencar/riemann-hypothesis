function run(){
 const pi=Math.PI,C=3/(8*pi),B0=6*Math.log(2)/pi;
 const K=y=>C*(y===0?1:Math.sin(y/4)/(y/4))**4;
 const phi=s=>s<=.5?1-6*s*s+6*s**3:2*(1-s)**3;
 const dp=s=>s<=.5?-12*s+18*s*s:-6*(1-s)**2;
 function sim(f,a,b,N){if(a===b)return 0;let h=(b-a)/N,S=f(a)+f(b);for(let j=1;j<N;j++)S+=(j%2?4:2)*f(a+j*h);return S*h/3;}
 function check(ok,msg){if(!ok)throw Error(msg);}
 function terms(a,e){let v=[[0,1]];for(let i=0;i<a.length;i++){let z=[];for(const [x,l] of v)for(let j=0;j<=e[i];j++)z.push([x+(e[i]-2*j)*a[i],l*(j%2?-1:1)]);v=z;}return v;}
 function products(a,e,u){let s=1,c=1,odd=0;for(let i=0;i<a.length;i++){let d=0,b=0;for(let j=0;j<=e[i];j++){const x=u*(e[i]-2*j)*a[i];b+=Math.cos(x);d+=(j%2?-1:1)*(e[i]%2?Math.sin(x):Math.cos(x));}s*=d;c*=b;odd+=e[i]%2;}return [odd%4===2?-s:s,c];}
 let vectors=0,physical=0,repeated=0,phaseChecks=0,comparisons=0,divisors=0,maxError=0,minGap=Infinity;
 function test(a,e,isPhysical){const v=terms(a,e);vectors++;physical+=+isPhysical;repeated+=+(e.some(x=>x>1));divisors+=v.length;
 const A=v.reduce((s,[x,l])=>s+l*Math.max(0,x),0);
 const odds=e.map((x,i)=>x%2?(x+1)*a[i]:0).filter(x=>x>0),endpoint=odds.length===2?-odds[0]*odds[1]:0;
 for(const u of [.25,1,3,7]){let [p,q]=products(a,e,u);let r=0,s=0;for(const [x,l] of v){r+=l*Math.cos(u*x);s+=Math.cos(u*x);}check(Math.abs(p-r)<1e-9&&Math.abs(q-s)<1e-9,"phase");phaseChecks+=2;}
 for(const T of [4,8,16]){
 let mid=A,G=0;for(const [x,l] of v){const s=T*Math.abs(x),I=sim(K,0,s,512),J=sim(y=>y*K(y),0,s,512),g=(B0-J)/(2*T),f=g-s*(.5-I)/T;mid+=l*f;G+=g;}
 const midSpec=-sim(u=>u===0?endpoint:(phi(u/T)-u/T*dp(u/T)/2)*products(a,e,u)[0]/(u*u),0,T,2048)/pi;
 const gSpec=sim(u=>u===0?6*v.length/(T*T):-(u/T)*dp(u/T)*products(a,e,u)[1]/(2*u*u),0,T,2048)/pi;
 const err=Math.max(Math.abs(mid-midSpec),Math.abs(G-gSpec));maxError=Math.max(maxError,err);check(err<2e-6,"quadrature "+err);check(mid-G<=A+2e-6&&A<=mid+G+2e-6&&G>=-2e-6,"bracket");minGap=Math.min(minGap,2*G);comparisons++;
 }}
 for(const e of [[1,1],[1,1,1,1],[1,1,1,1,1,1],[1,1,1,1,1,1,1,1],[3,1],[2,1,1],[2,2,1,1],[3,2,1],[1,3,3,1]])for(let j=0;j<6;j++){let a=e.map((_,i)=>1+((i*17+j*13+i*j*7)%29));let z=a.reduce((s,x,i)=>s+x*e[i],0);test(a.map(x=>2*x/z),e,false);}
 for(const n of [64,128,256,512]){let found=0;for(let t=n*n+1;t<(n+1)*(n+1)&&found<18;t++){let z=t,p=[],e=[];for(let d=2;d*d<=z;d++)if(z%d===0){let j=0;while(z%d===0){z/=d;j++;}p.push(d);e.push(j);}if(z>1){p.push(z);e.push(1);}if(e.reduce((s,x)=>s+x,0)%2||e.every(x=>x%2===0)||p[0]<=n**.12)continue;test(p.map(x=>Math.log(x)/Math.log(n)),e,true);found++;}}
 let geometry=0,mixChecks=0,minDominance=Infinity;
 const T=2**20;
 for(let j=0;j<=20;j++){let alpha=j/20;let best=null;for(const s of [.25,.5,1,2]){let I=sim(K,0,s,1024),J=sim(y=>y*K(y),0,s,1024),F=alpha*(B0-J)-s*(.5-I);if(!best||Math.abs(F)>Math.abs(best.F))best={s,F};}
 for(const [a,mask] of [[[31,69,11,12,13,64],3],[[11,20,69,13,22,65],7]]){
 const D=400*T,shift=best.s*200;let w=a.map(x=>x*4*T);w[0]+=shift;w[5]-=shift;
 let count=0;for(let m=0;m<64;m++){let X=2*D-2*w.reduce((sum,x,i)=>sum+((m>>i)&1)*x,0);if(m===mask||m===(63^mask)){check(Math.abs(X)*T===best.s*D,"central exact");count++;}else check(Math.abs(X)*50>=D,"separated");geometry++;}
 check(count===2,"count");const tail=62*C*4**4/(3*(T/50)**2);check(2*Math.abs(best.F)>tail,"dominance");minDominance=Math.min(minDominance,2*Math.abs(best.F)-tail);mixChecks++;
 }}
 return {vectors,physical,repeated,phaseChecks,comparisons,divisors,maxError,minGap,geometry,mixChecks,minDominance};
}
console.log(JSON.stringify(run(),null,2));
