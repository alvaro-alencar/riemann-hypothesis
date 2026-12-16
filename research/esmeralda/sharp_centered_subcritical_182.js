"use strict";
const run = () => {
  const max=300000, spf=new Int32Array(max+1), lam=new Int8Array(max+1), mu=new Int8Array(max+1), wt=new Int32Array(max+1), vm=new Int32Array(max+1);
  lam[1]=mu[1]=1;
  for(let p=2;p<=max;p++)if(!spf[p])for(let j=p;j<=max;j+=p)if(!spf[j])spf[j]=p;
  for(let t=2;t<=max;t++){let p=spf[t],u=t/p;lam[t]=-lam[u];mu[t]=u%p===0?0:-mu[u];wt[t]=wt[u]+p%13+1;vm[t]=(u===1||spf[u]===p&&vm[u]>0)?p%13+1:0;}
  const gcd=(a,b)=>{while(b){let r=a%b;a=b;b=r}return a};
  const divs=t=>{let ds=[1];while(t>1){let p=spf[t],s=1,old=ds.slice();while(t%p===0){t/=p;s*=p;for(let d of old)ds.push(d*s)}}return ds};
  const assert=(v,msg)=>{if(!v)throw Error(msg)};
  let parity=0,squares=0,windows=0,floors=0,exactEndpoints=0,filter=0,freeze=0;
  for(let t=2;t<=max;t++){let root=Math.floor(Math.sqrt(t));let ds=divs(t),A=0,r=0;for(let d of ds){if(d*d<t)A+=lam[d]*(wt[t]-2*wt[d]);if(t%(d*d)===0)r+=vm[t/(d*d)];}
    if(root*root===t){squares++;continue}
    assert((lam[t]===-1?A:0)===r,"parity "+t);parity++;
  }
  for(let n of [20,37,64,127,255,500])for(let shift of [0,1,2,3,5,7,13])for(let h4 of [1,7,15,4*n,8*n,12*n]) {
    let x4=4*n*n+shift,h=h4/4,x=x4/4,y=(x4+h4)/4,cut=Math.floor(Math.sqrt(x)),D=Math.floor(Math.sqrt(y)),base=Math.floor(x),end=Math.floor(y);
    if(end>max)continue;
    for(let Q of [1,6,30,210]){
      let direct0=0,short0=0,directFrozen=0,byFloor=0,byFloor0=0,exactLog=0,extra=0,absPairs=0;
      for(let t=base+1;t<=end;t++)if(gcd(t,Q)===1)for(let d of divs(t))if(d*d<t){direct0+=lam[d];exactLog+=lam[d]*Math.log(t/(d*d));if(d<=cut){short0+=lam[d];directFrozen+=lam[d]*Math.log(x/(d*d));absPairs++}else extra++}
      let rad=divs(Q).filter(e=>mu[e]!==0);
      for(let d=1;d<=cut;d++)if(gcd(d,Q)===1){
        let count=0;
        for(let e of rad){let denom=4*d*e,F=Math.floor((x4+h4)/denom)-Math.floor(x4/denom);let brute=0;for(let j=Math.floor(x4/denom)+1;j*denom<=x4+h4;j++)brute++;
          assert(F===brute,"floor");floors++;if(x4%denom===0||(x4+h4)%denom===0)exactEndpoints++;count+=mu[e]*F}
        let b=0;for(let m=Math.floor(x/d)+1;m*d<=y;m++)if(gcd(m,Q)===1)b++;
        assert(b===count,"filter");filter++;
        byFloor0+=lam[d]*count;byFloor+=lam[d]*count*Math.log(x/(d*d));
      }
      assert(byFloor0===short0&&Math.abs(direct0-short0)<=extra,"cut count");
      assert(Math.abs(byFloor-directFrozen)<1e-8*(1+Math.abs(directFrozen)),"frozen log");
      assert(Math.abs(exactLog-directFrozen)<=absPairs*Math.log(y/x)+extra*Math.log(y/x)+1e-8,"freeze");freeze++;windows++;
    }
  }
  // Exponents, in units 1/3000. delta=100, L=240, eps=3.
  const d=100,L=240,eps=3,U=300,R=(3000-3*d)/2,F=5*d;
  const i=1500+2*d+2*U, iiSaving=Math.min(L,(R-F-L)/2,R/2)/2-2*eps;
  assert(i<3000-d&&iiSaving>d&&3000-d<2910,"exponents");
  return {parity,squares,windows,floors,exactEndpoints,filter,freeze,budget:{scale:3000,typeI:i,typeIISaving:iiSaving,target:3000-d,final:2910}};
};
const a=run(), b=run();
if(JSON.stringify(a)!==JSON.stringify(b)) throw Error("replay");
console.log(JSON.stringify(a));
