function run(){
 const assert=(b,m)=>{if(!b)throw Error(m)}, Lmax=1025**2;
 const spf=new Uint32Array(Lmax+1);for(let i=2;i<=Lmax;i++)if(!spf[i]){spf[i]=i;if(i*i<=Lmax)for(let j=i*i;j<=Lmax;j+=i)if(!spf[j])spf[j]=i;}
 const factor=t=>{const a=[];while(t>1){const p=spf[t];a.push(p);t/=p}return a};
 const divs=a=>{let v=[[1,1]];for(const p of a)v=v.concat(v.map(([d,s])=>[d*p,-s]));return v};
 const simpson=(f,a,b,k)=>{if(b<=a)return 0;k=2*Math.ceil(k/2);const h=(b-a)/k;let s=f(a)+f(b);for(let j=1;j<k;j++)s+=(j%2?4:2)*f(a+j*h);return s*h/3};
 const phi=s=>s>1?0:s<0.5?1-6*s*s+6*s*s*s:2*(1-s)**3;
 const kernel=(y,T)=>{let z=T*y/4;return 3*T/(8*Math.PI)*(z===0?1:Math.sin(z)/z)**4};
 function xterms(a){let out=[[a.reduce((s,x)=>s+x,0),1]];for(const x of a)out=out.concat(out.map(([y,s])=>[y-2*x,-s]));return out;}
 const direct=(terms,y=0)=>terms.reduce((s,[x,e])=>s+e*Math.max(x-y,0),0);
 function spectral(a,T,steps=1024){
  const r=a.length,sign=-((-1)**(r/2))*2**r/Math.PI;
  const f=u=>u===0?(r===2?a[0]*a[1]:0):phi(u/T)*a.reduce((p,x)=>p*Math.sin(u*x),1)/(u*u);
  return sign*(simpson(f,0,T/2,steps)+simpson(f,T/2,T,steps));
 }
 let convChecks=0,phaseChecks=0,stripChecks=0,bandChecks=0,identityChecks=0,physicalTerms=0,maxConvError=0,maxPhaseError=0;
 for(let r of [2,4,6,8])for(let j=0;j<9;j++){
   let a=Array.from({length:r},(_,i)=>(2+((i*11+j*7+i*j)%19))/23);
   const terms=xterms(a),S=a.reduce((s,x)=>s+x,0);
   for(let u of [0,.25,.75,2,3.5,8]){
      let re=terms.reduce((s,[x,e])=>s+e*Math.cos(u*x),0),pr=2**r*((-1)**(r/2))*a.reduce((s,x)=>s*Math.sin(u*x),1);
      maxPhaseError=Math.max(maxPhaseError,Math.abs(re-pr));assert(Math.abs(re-pr)<2e-11,"phase product");phaseChecks++;
   }
   for(let T of [2,8,24]){
      const cuts=[...new Set([0,S,...terms.map(([x])=>Math.abs(x)).filter(x=>x>0&&x<S)])].sort((a,b)=>a-b);
      let conv=0;for(let k=1;k<cuts.length;k++){const a=cuts[k-1],b=cuts[k];conv+=simpson(y=>2*kernel(y,T)*direct(terms,y),a,b,Math.max(64,Math.ceil((b-a)*T*48)));}
      const spec=spectral(a,T,4096),err=Math.abs(conv-spec);
      maxConvError=Math.max(maxConvError,err);assert(err<2e-7,"convolution/frequency "+err);convChecks++;
   }
 }
 const rows=[];
 for(let n of [32,64,128,256,512,1024]){
   const X=n*n,Y=(n+1)**2,H=2*n+1,L=Math.log(n),z=Math.floor(n**.1);
   const items=[];
   for(let t=X+1;t<Y;t++){let ps=factor(t);if(ps[0]<=z||new Set(ps).size!==ps.length||ps.length%2)continue;let ds=divs(ps);let a=ps.map(p=>Math.log(p)/L),terms=xterms(a);let A=ds.reduce((s,[d,e])=>s+(d<=n?e*Math.log(t/(d*d)):0),0)/L;
     assert(Math.abs(A-direct(terms))<1e-11,"centered hinge");identityChecks++;items.push({t,ds,a,A,w:30*((t-X)/H)**2*((Y-t)/H)**2});physicalTerms++;
   }
   for(let [k,l] of [[1,1],[101,100],[11,10],[2,1]]){
      let directCount=0;for(const {t,ds} of items)for(const [u] of ds){const v=t/u;if(k*u>=l*v&&k*v>=l*u){directCount++;assert(l*u*u<k*Y&&k*u*u>l*X,"outer band");bandChecks++;}}
      let count=0;
      for(let u=Math.max(1,Math.floor(Math.sqrt(X*l/k)));u<=Math.ceil(Math.sqrt(Y*k/l));u++){
        for(let v=Math.floor(X/u)+1;v<=Math.floor((Y-1)/u);v++){
          if(k*u<l*v||k*v<l*u)continue;
          const ps=factor(u*v);if(ps[0]<=z||new Set(ps).size!==ps.length||ps.length%2)continue;count++;
        }
      }
      assert(count===directCount,"strip pair vs divisors");stripChecks++;
   }
   const errors=[];for(let T of [4,8,16]){
      let err=0,errSigned=0;for(const {a,A,w} of items){let B=spectral(a,T,256);err+=w*Math.abs(B-A)*L/H;errSigned+=w*(B-A)*L/H;}
      errors.push({T,absolute:err,signed:errSigned});
   }
   rows.push({n,z,terms:items.length,errors});
 }
 return {convChecks,phaseChecks,stripChecks,bandChecks,identityChecks,physicalTerms,maxConvError,maxPhaseError,rows};
}
console.log(JSON.stringify(run(),null,2));
