"use strict";
function run() {
  const N=65536, mu=new Int32Array(N+1), lam=new Int32Array(N+1), spf=new Int32Array(N+1);
  mu[1]=lam[1]=1;
  for(let j=2;j<=N;j++){if(!spf[j]){for(let k=j;k<=N;k+=j)if(!spf[k])spf[k]=j;}
    const p=spf[j],m=j/p;lam[j]=-lam[m];mu[j]=m%p===0?0:-mu[m];}
  const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
  let vaughan=0,square=0,coprime=0;
  for(const U of [2,8,32,128]){
    const short=new Int32Array(N+1),long=new Int32Array(N+1),a=new Int32Array(N+1),b=new Int32Array(N+1);
    for(let d=1;d<=N;d++)if(mu[d])for(let k=d;k<=N;k+=d)(d<=U?short:long)[k]+=mu[d];
    for(let d=1;d<=U;d++)if(mu[d])for(let k=d;k<=N;k+=d)a[k]+=mu[d]*short[k/d];
    for(let d=U+1;d<=N;d++)if(mu[d])for(let k=d;k<=N;k+=d)b[k]+=mu[d]*long[k/d];
    for(let k=1;k<=N;k++){assert(mu[k]===2*(k<=U?mu[k]:0)-a[k]+b[k],"Vaughan "+U+" "+k);vaughan++;}
  }
  const l2=new Int32Array(N+1);
  for(let a=1;a*a<=N;a++)for(let m=1;a*a*m<=N;m++)l2[a*a*m]+=mu[m];
  for(let k=1;k<=N;k++){assert(l2[k]===lam[k],"square "+k);square++;}
  function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
  for(const Q of [1,30,210]){
    const out=new Int32Array(N+1);
    for(let e=1;e<=Q;e++)if(Q%e===0&&mu[e]!==0)for(let k=e;k<=N;k+=e)out[k]+=lam[k/e];
    for(let k=1;k<=N;k++){assert(out[k]===(gcd(k,Q)===1?lam[k]:0),"Q "+Q+" "+k);coprime++;}
  }
  const phase=(x)=>2*Math.PI*(x-Math.floor(x));let correlations=0,maxRel=0;
  // Unweighted inner second moment: direct square versus pair expansion, with product cut.
  for(const P of [8,16,32])for(const R of [48,96])for(const B of [P*R+3,2*P*R-1])for(const h of [1,3]){
    const T=(P*R)**2*h,lo=P*R,hi=B, len=7;
    let direct=0,expanded=0;
    for(let r=R;r<2*R;r++){
      let re=0,im=0;
      for(let p=P;p<P+len;p++)if(lo<p*r&&p*r<=hi){const f=phase(T/(p*r));re+=mu[p]*Math.cos(f);im+=mu[p]*Math.sin(f);}
      direct+=re*re+im*im;
    }
    for(let p=P;p<P+len;p++)for(let q=P;q<P+len;q++){
      let z=0;
      for(let r=R;r<2*R;r++)if(lo<p*r&&p*r<=hi&&lo<q*r&&q*r<=hi){
        z+=Math.cos(phase(T/(p*r))-phase(T/(q*r)));
      }
      expanded+=mu[p]*mu[q]*z;
    }
    const rel=Math.abs(direct-expanded)/Math.max(1,direct);
    assert(rel<1e-10,"second moment");maxRel=Math.max(maxRel,rel);correlations++;
  }
  const samples=[];
  for(const n of [1024,4096,16384,65536])for(const Q of [1,210])for(const h of [1,3]){
    let re=0,im=0;
    for(let d=n/2+1;d<=n;d++)if(gcd(d,Q)===1){let f=phase(h*n*n/d);re+=lam[d]*Math.cos(f);im+=lam[d]*Math.sin(f);}
    samples.push({n,Q,h,absOverN:Math.hypot(re,im)/n});
  }
  return {vaughan,square,coprime,correlations,maxRel,samples};
}
console.log(JSON.stringify(run(),null,2));
