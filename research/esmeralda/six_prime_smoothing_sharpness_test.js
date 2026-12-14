function run(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const cases=[{a:[31,69,11,12,13,64],S:3,sign:1},{a:[11,20,69,13,22,65],S:7,sign:-1}];
 const pop=m=>{let k=0;for(;m;m>>=1)k+=m&1;return k};
 const phi=s=>s<=.5?1-6*s*s+6*s*s*s:2*(1-s)**3;
 function error(a,T){
   const total=a.reduce((x,y)=>x+y,0);let A=0;
   for(let m=0;m<64;m++){let x=total;for(let j=0;j<6;j++)if(m>>j&1)x-=2*a[j];A+=(pop(m)%2?-1:1)*Math.max(0,x)}
   let z=0,k=Math.ceil(T/.04/2)*2,h=T/k;
   for(let j=1;j<k;j++){let u=j*h,p=1;for(let v of a)p*=Math.sin(u*v);z+=(j%2?4:2)*phi(u/T)*p/(u*u)}
   return (64/Math.PI)*z*h/3-A;
 }
 let geometry=0,signChecks=0,physical=0,physicalMatched=0;const rows=[];
 const D=1000000;
 for(const {a,S,sign} of cases){
   let hits=[],gap=200;
   for(let m=0;m<64;m++){let x=100;for(let i=0;i<6;i++)if(m>>i&1)x-=a[i];if(!x)hits.push(m);else gap=Math.min(gap,Math.abs(x))}
   assert(hits.length===2&&hits.includes(S)&&hits.includes(63^S)&&gap>=2,"unique hyperplane");
   for(const T of [512,1024,2048]){
     let min=Infinity,max=0;
     for(let j=0;j<24;j++){
       let w=a.map(x=>x*10000);for(let i=1;i<=4;i++)w[i]+=((j*97+i*67)%201)-100;
       w[0]=D-w.slice(1,5).reduce((s,v,i)=>s+((S>>(i+1))&1?v:0),0)+Math.floor(((j%7)-3)*D/(64*T));
       w[5]=2*D-w.slice(0,5).reduce((x,y)=>x+y,0);
       for(let m=0;m<64;m++){let x=2*D;for(let i=0;i<6;i++)if(m>>i&1)x-=2*w[i];if(m===S||m===(63^S))assert(Math.abs(x)*T<=D,"strip");else assert(Math.abs(x)>=D/50,"separation");geometry++}
       let e=error(w.map(x=>x/D),T);assert(sign*e>0,"signed spectral error");signChecks++;min=Math.min(min,sign*e*T);max=Math.max(max,sign*e*T);
     }rows.push({S:pop(S),T,minScaled:min,maxScaled:max});
   }
 }
 const M=2000000,sv=new Uint8Array(M+1).fill(1);sv[0]=sv[1]=0;for(let p=2;p*p<=M;p++)if(sv[p])for(let j=p*p;j<=M;j+=p)sv[j]=0;
 function nearest(x,exclude=[]){let a=Math.round(x);for(let d=0;d<10000;d++)for(let p of [a+d,a-d])if(p>=2&&p<=M&&sv[p]&&!exclude.includes(p))return p;throw Error("prime not found")}
 for(const {a,S,sign} of cases)for(const scale of [16,17,18,19,20])for(let j=0;j<8;j++){
   let p=a.slice(0,5).map((v,i)=>nearest(Math.exp(scale*v/100+((j*13+i*7)%11-5)/100)));
   if(new Set(p).size!==5)continue;
   let target=1;for(let i=0;i<5;i++)target*=((S>>i)&1)?p[i]:1/p[i];p.push(nearest(target,p));
   let t=p.reduce((s,v)=>s*BigInt(v),1n);let n=BigInt(Math.floor(Math.sqrt(Number(t))));while((n+1n)**2n<=t)n++;while(n*n>t)n--;
   assert(n*n<t&&t<(n+1n)**2n&&p.every(q=>BigInt(q)<=n&&sv[q])&&new Set(p).size===6,"physical factors");
   let w=p.map(v=>Math.log(v)/Math.log(Number(n)));for(let T of [32,64,128]){let e=error(w,T);physical++;if(sign*e>0)physicalMatched++;}
 }
 return {geometry,signChecks,physical,physicalMatched,rows};
}
console.log(JSON.stringify(run(),null,2));
