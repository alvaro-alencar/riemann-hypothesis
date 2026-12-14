function run(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const choose=(n,k)=>{let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return Math.round(x)};
 const pop=x=>{let k=0;for(;x;x>>=1)k+=x&1;return k};
 const cfg=[{m:3,cnum:11,cden:40,a:[2800,3300,3900,3000,3400,3600]},{m:4,cnum:11,cden:50,a:[2300,2400,2600,2700,2250,2450,2550,2750]}];
 function phi(k,s){if(s>=1)return 0;let f=x=>{let v=0;for(let j=0;j<=2*k;j++)v+=(-1)**j*choose(2*k,j)*Math.max(0,1-x-j/k)**(2*k-1);return v};return f(Math.abs(s))/f(0)}
 function direct(a){let r=a.length,total=a.reduce((s,x)=>s+x,0),sum=0;for(let mask=0;mask<(1<<r);mask++){let x=total;for(let j=0;j<r;j++)if(mask>>j&1)x-=2*a[j];sum+=(-1)**pop(mask)*Math.max(0,x)}return sum}
 function error(a,k,T){let m=a.length/2,h=T/(2*Math.ceil(T/.08/2)),steps=Math.round(T/h),v=0;for(let j=1;j<steps;j++){let u=j*h,p=1;for(let x of a)p*=Math.sin(u*x);v+=(j%2?4:2)*phi(k,u/T)*p/(u*u)}return -((-1)**m)*2**(2*m)/Math.PI*v*h/3-direct(a)}
 let phiChecks=0,geometry=0,spectral=0,physical=0,physicalSigns=0;const rows=[];
 for(let j=0;j<=100;j++){let s=j/100,old=s<=.5?1-6*s*s+6*s*s*s:2*(1-s)**3;assert(Math.abs(phi(2,s)-old)<1e-12,"phi2");for(let k of [2,3,4]){assert(phi(k,s)>=-1e-12&&phi(k,s)<=1+1e-12,"phi range");phiChecks++}}
 for(const {m,cnum,cden,a} of cfg){
  let r=2*m,D=10000,sg=(-1)**m;
  for(let k of [2,3,4])for(let T of [64,128,256]){
   let min=Infinity,max=0;
   for(let j=0;j<16;j++){
    let w=a.slice();for(let i=1;i<r-1;i++)w[i]+=((j*19+i*13)%21)-10;
    w[0]=D-w.slice(1,m).reduce((s,x)=>s+x,0)+Math.floor((j%5-2)*D/(32*T));
    w[r-1]=2*D-w.slice(0,r-1).reduce((s,x)=>s+x,0);
    assert(w.every(x=>x*cden>D*cnum),"cutoff");
    for(let mask=0;mask<(1<<r);mask++){let z=2*D;for(let i=0;i<r;i++)if(mask>>i&1)z-=2*w[i];if(pop(mask)!==m)assert(Math.abs(z)*cden>=2*D*((m+1)*cnum-cden),"noncentral separation");if(mask===(1<<m)-1)assert(Math.abs(z)*T<=D,"central strip");geometry++}
    let e=sg*error(w.map(x=>x/D),k,T);assert(e>0,"central strip sign");spectral++;min=Math.min(min,T*e);max=Math.max(max,T*e);
   }
   rows.push({m,k,T,minScaled:min,maxScaled:max});
  }
 }
 const M=500000,sv=new Uint8Array(M+1).fill(1);sv[0]=sv[1]=0;for(let p=2;p*p<=M;p++)if(sv[p])for(let j=p*p;j<=M;j+=p)sv[j]=0;
 function near(x,used){let y=Math.round(x);for(let d=0;d<5000;d++)for(let p of [y+d,y-d])if(p>=2&&p<=M&&sv[p]&&!used.includes(p))return p;throw Error("prime")}
 for(const {m,cnum,cden,a} of cfg)for(let scale of [20,23,26,29])for(let j=0;j<5;j++){
  let p=[];for(let i=0;i<2*m-1;i++)p.push(near(Math.exp(scale*a[i]/10000+((j*13+i*7)%11-5)/100),p));
  let target=1;for(let i=0;i<p.length;i++)target*=i<m?p[i]:1/p[i];p.push(near(target,p));
  let t=p.reduce((s,v)=>s*BigInt(v),1n),n=BigInt(Math.floor(Math.sqrt(Number(t))));while((n+1n)**2n<=t)n++;while(n*n>t)n--;
  if(!p.every(q=>BigInt(q)**BigInt(cden)>n**BigInt(cnum)))continue;
  assert(n*n<t&&t<(n+1n)**2n&&new Set(p).size===2*m&&p.every(q=>sv[q]&&BigInt(q)<=n),"physical");
  let w=p.map(q=>Math.log(q)/Math.log(Number(n)));for(let k of [2,3,4])for(let T of [16,32,64]){let e=(-1)**m*error(w,k,T);physical++;if(e>0)physicalSigns++}
 }
 return {phiChecks,geometry,spectral,physical,physicalSigns,rows};
}
console.log(JSON.stringify(run(),null,2));
