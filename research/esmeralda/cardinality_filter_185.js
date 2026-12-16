"use strict";
function run(){
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  const N=4096, lam=new Int8Array(N+1), sp=new Int32Array(N+1), logs=new Int32Array(N+1), mang=new Int32Array(N+1);
  lam[1]=1;
  for(let p=2;p<=N;p++)if(!sp[p])for(let k=p;k<=N;k+=p)if(!sp[k])sp[k]=p;
  for(let m=2;m<=N;m++){let p=sp[m], r=m/p;lam[m]=-lam[r];logs[m]=p+logs[r];let t=m;while(t%p===0)t/=p;if(t===1)mang[m]=p;}
  const ps=[2,3,5,7,11,101,1009,10007], divs=[];
  let conv=0,unsigned=0,windows=0,perE=0,tail=0,fold=0,budgets=0;
  for(let mask=0;mask<256;mask++){
    const pp=ps.filter((p,j)=>((mask>>j)&1)),ds=[[1,1]];
    for(const p of pp)for(const [b,s] of ds.slice())ds.push([b*p,-s]);
    const cop=m=>pp.every(p=>m%p!==0);
    for(let d=1;d<=N;d++){
      let s=0,t=0;
      for(const [b,mu] of ds)if(d%b===0){s+=lam[d/b];t+=mu;}
      assert(s===(cop(d)?lam[d]:0),"mobile Liouville");
      assert(t===Number(cop(d)),"unsigned filter");conv++;unsigned++;
    }
    divs.push({pp,ds});
  }
  for(const {pp,ds} of divs){
    const cop=m=>pp.every(p=>m%p!==0);
    for(const n of [12,19,37,61])for(const off of [0,1,3])for(const h4 of [0,3,4*n,8*n+4]){
      const x4=4*n*n+off,t4=x4+h4;
      const lo=Math.floor(x4/4),hi=Math.floor(t4/4),w=d=>1+(13*d%11);
      let direct=0,maxAbs=0;
      const rows=[];
      for(let t=lo+1;t<=hi;t++){
        let v=0,a=0;
        for(let d=1;d<=n;d++)if(t%d===0&&cop(d)){v+=lam[d]*w(d);a+=w(d);}
        rows.push([t,v]);maxAbs=Math.max(maxAbs,a);if(cop(t))direct+=v;
      }
      let expanded=0;
      for(const [e,mu] of ds){
        let f=0,exact=0,ct=0;
        for(let d=1;d<=n;d++)if(cop(d))
          f+=lam[d]*w(d)*(Math.floor(t4/(4*e*d))-Math.floor(x4/(4*e*d)));
        for(const [t,v] of rows)if(t%e===0){exact+=v;ct++;}
        assert(f===exact,"floor expansion");perE++;
        for(const cut of [1,3,7])if(e>cut){assert(Math.abs(f)<=ct*maxAbs,"large-e physical count");tail++;}
        expanded+=mu*f;
      }
      assert(direct===expanded,"window inclusion exclusion");windows++;
    }
  }
  for(let t=2;t<=N;t++){
    if(Number.isInteger(Math.sqrt(t)))continue;
    let a=0,r=0;
    for(let d=1;d*d<t;d++)if(t%d===0)a+=lam[d]*(logs[t]-2*logs[d]);
    for(let k=1;k*k<=t;k++)if(t%(k*k)===0)r+=mang[t/(k*k)];
    assert((lam[t]===-1?a:0)===r,"parity fold");fold++;
  }
  const target=104*8,maxima=[-1,-1,-1]; // denominator 112*8
  for(let D=104;D<=112;D++)for(let a=0;a<=8;a++)for(let b=0;b<=8;b++){
    const v=[8*(D-b-2*a-8),8*56+2*8+2*16+3*D-5*b-10*a,2*8+7*D-7*b-14*a];
    for(let j=0;j<3;j++){assert(v[j]<=target,"type II budget");maxima[j]=Math.max(maxima[j],v[j]);}
    budgets++;
  }
  assert(56+2*8+2*16===104,"type I budget");
  assert(112-4*8>2*16,"Vaughan support");
  assert(6000+4200+1470+343>12000,"log2 < .7 via exp series");
  assert(13000+490+28<13580,"primorial margin on denominator 14000");
  return {conv,unsigned,windows,perE,tail,fold,budgets,scale:896,target,maxima};
}
console.log(JSON.stringify(run()));
