function run(){
  function ok(x,msg){if(!x)throw Error(msg)}
  function bin(n,j){let a=1;for(let i=1;i<=j;i++)a=a*(n-i+1)/i;return a}
  function raw(k,s,d=0){let z=0,t=1-Math.abs(s),r=2*k-1-d;for(let j=0;j<=2*k;j++)z+=(-1)**j*bin(2*k,j)*Math.max(0,t-j/k)**r;return z}
  function phi(k,s){return Math.abs(s)>=1?0:raw(k,s)/raw(k,0)}
  function dp(k,s){return s<=0||s>=1?0:-(2*k-1)*raw(k,s,1)/raw(k,0)}
  function psi(k,s){return phi(k,s)-s*dp(k,s)}
  function sim(f,b,steps){if(!b)return 0;let n=2*Math.ceil(steps/2),h=b/n,z=f(0)+f(b);for(let i=1;i<n;i++)z+=(i%2?4:2)*f(i*h);return z*h/3}
  function K(k,y){let fac=1;for(let j=1;j<=2*k-1;j++)fac*=j;let f0=k**(2*k)*raw(k,0)/fac;let a=y/(2*k);return (a===0?1:Math.sin(a)/a)**(2*k)/(2*Math.PI*f0)}
  function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true}
  function next(x){while(!prime(x))x++;return x}
  function root(t){let a=0n,b=1n;while(b*b<=t)b*=2n;while(b-a>1n){let x=(a+b)/2n;if(x*x<=t)a=x;else b=x}return a}
  let multiplierChecks=0,geometryChecks=0,physicalVectors=0,comparisons=0,centralChecks=0,maxError=0,maxPsi2=0,flattening=[];
  for(let k=2;k<=4;k++){for(let j=0;j<=300;j++){let s=j/300;ok(dp(k,s)<1e-8&&psi(k,s)>=-1e-8,"multiplier");if(k===2){let exact=s<=.5?1+6*s*s-12*s**3:2*(1-s)**2*(1+2*s);ok(Math.abs(psi(k,s)-exact)<1e-10,"explicit psi");maxPsi2=Math.max(maxPsi2,psi(k,s))}multiplierChecks++}for(let s of [.1,.05,.025])flattening.push([k,s,Math.abs(phi(k,s)-1),Math.abs((phi(k,s)+psi(k,s))/2-1)])}
  for(let m=2;m<=4;m++)for(let j=0;j<8;j++){
    let a=[],physical=j>=4;
    if(physical){let p=Array.from({length:2*m},(_,i)=>next(1009+47*i+29*j+(i===2*m-1?j*83:0)));ok(new Set(p).size===p.length,"distinct");let t=p.reduce((x,y)=>x*BigInt(y),1n),n=root(t);ok(n*n<t&&t<(n+1n)**2n,"window");for(let x of p)ok(BigInt(x)**BigInt(2*m*(m+1))>n**BigInt(2*m+1),"roughness");a=p.map(x=>Math.log(x)/Math.log(Number(n)));physicalVectors++;
    }else{let w=Array.from({length:2*m},(_,i)=>1000+((i*37+j*53)%121)-60);let sum=w.reduce((x,y)=>x+y,0);a=w.map(x=>2*x/sum)}
    let total=a.reduce((x,y)=>x+y,0),terms=[],A=0;
    for(let mask=0;mask<1<<a.length;mask++){let x=total,r=0;for(let i=0;i<a.length;i++)if(mask>>i&1){x-=2*a[i];r++}let sign=(-1)**r;A+=sign*Math.max(0,x);if(r!==m){ok(Math.abs(x)>0.1,"separation");geometryChecks++}terms.push({x:Math.abs(x),sign,r})}
    for(let k=2;k<=4;k++)for(let T of [12,36]){
      let eplus=0,eminus=0,noncentral=0,cent=0;
      for(let {x,sign,r} of terms){
        let s=T*x,steps=Math.max(128,Math.ceil(s*32)),mass=sim(y=>K(k,y),s,steps);
        let em=-x*(.5-mass),ep=(-s/2+sim(y=>(s-y)*K(k,y),s,steps))/T;
        ok(em<=2e-9,"hinge minorant");eminus+=sign*em;eplus+=sign*ep;
        if(r===m){cent+=sign*em;centralChecks++}else noncentral+=Math.abs(em)
      }
      ok((-1)**m*cent<=1e-8,"central direction");
      ok(Math.max(0,(-1)**m*eminus)<=noncentral+1e-8,"wrong-side residual");
      let factor=-((-1)**m)*2**(2*m)/Math.PI;
      let integrand=(u,mode)=>u===0?0:factor*a.reduce((p,v)=>p*Math.sin(u*v),1)*(mode?psi(k,u/T):phi(k,u/T))/(u*u);
      let plus=sim(u=>integrand(u,0),T,4096),minus=sim(u=>integrand(u,1),T,4096);
      let err=Math.max(Math.abs(plus-A-eplus),Math.abs(minus-A-eminus));
      ok(err<2e-6,"quadrature "+err);maxError=Math.max(maxError,err);comparisons+=2;
    }
  }
  return {multiplierChecks,geometryChecks,physicalVectors,comparisons,centralChecks,maxError,maxPsi2,flattening};
}
console.log(JSON.stringify(run(), null, 2));
