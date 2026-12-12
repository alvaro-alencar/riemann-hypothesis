"use strict";
function run(){
  const out={syntheticStates:0,blockTelescoping:0,witnessFactorizations:0,windows:0,windowConfigurations:0,marginalExpansion:0,l1Bounds:0,supportUniqueness:0,rationalBudgets:0};
  const ok=(v,m)=>{if(!v)throw Error(m)};
  const abs=x=>x<0n?-x:x;
  const C=(r,k)=>{if(k<0||k>r)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(r-i+1)/BigInt(i);return b};
  const U=(r,k)=>{let v=0n;for(let i=0;i<=k;i++)v+=(i%2?-1n:1n)*C(r,i);return v};
  const pow8=r=>8n**BigInt(r);
  function state(rs,ks){
    const us=rs.map((r,i)=>U(r,ks[i])), es=rs.map(r=>r===0?1n:0n);
    let total=1n,exact=1n,err=0n,major=0n,prior=1n;
    for(let j=0;j<rs.length;j++){ok(us[j]>=es[j]&&us[j]>=0n&&us[j]<=2n**BigInt(rs[j]),"Bonferroni");
      ok(us[j]-es[j]<=C(rs[j],ks[j]+1),"gap");
      const tail=es.slice(j+1).reduce((a,b)=>a*b,1n);
      err+=prior*(us[j]-es[j])*tail;
      major+=prior*C(rs[j],ks[j]+1)*tail;
      prior*=us[j];total*=us[j];exact*=es[j];out.blockTelescoping++;
      if(rs[j]>=ks[j]+1){let w=ks[j]+1,r=rs.reduce((a,b)=>a+b,0);ok(pow8(r)===pow8(w)*pow8(r-w),"witness factor");out.witnessFactorizations++}
    }
    ok(total-exact===err&&err<=major,"telescoping");
    return {total,exact,major};
  }
  for(let a=0;a<=9;a++)for(let b=0;b<=8;b++)for(let c=0;c<=7;c++)for(let K=0;K<=4;K++){
    state([a,b,c],[2*K,2*K+2,2*K+4]);out.syntheticStates++;
  }
  const blocks=[[7,11,13,17],[3,5],[2]], marked=[19,23,29,31];
  const subsets=ps=>{let a=[{d:1,s:1n,k:0}];for(const p of ps)a=a.concat(a.map(q=>({d:q.d*p,s:-q.s,k:q.k+1})));return a};
  const D=subsets(marked).filter(v=>v.d<=600).map(v=>v.d);
  const fac=t=>{let x=t,ps=[];for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;if(x%p===0)return null;ps.push(p)}if(x>1)ps.push(x);return ps};
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  const logs=ps=>ps.reduce((a,p)=>a+BigInt(p%13+1),0n);
  for(let n=25;n<=145;n+=3){
    out.windows++;
    const ts=[];
    for(let t=n*n+1;t<(n+1)*(n+1);t++){const ps=fac(t);if(!ps)continue;const L=logs(ps),h=BigInt(t-n*n),H=BigInt(2*n+1),W=30n*h*h*(H-h)*(H-h);let A0=0n,A1=0n;
      for(const q of subsets(ps))if(q.d<=n){A0+=q.s;A1+=q.s*(L-2n*logs(ps.filter(p=>q.d%p===0)))}
      ts.push({t,ps,rs:blocks.map(b=>b.filter(p=>t%p===0).length),A0:W*A0,A1:W*A1})
    }
    for(const ks of [[0,0,0],[0,2,4],[2,0,2],[2,2,2],[4,4,4]]){
      let coeff=[{d:1,s:1n}];for(let i=0;i<blocks.length;i++)coeff=coeff.flatMap(a=>subsets(blocks[i]).filter(b=>b.k<=ks[i]).map(b=>({d:a.d*b.d,s:a.s*b.s})));
      let support=new Set();for(const d of D)for(const a of coeff){const v=d*a.d;ok(!support.has(v),"unique product");support.add(v);out.supportUniqueness++}
      for(const Q of [1,6,35])for(const j of [0,1]){
        out.windowConfigurations++;
        const values=ts.filter(x=>gcd(x.t,Q)===1).map(x=>({...x,m:j?x.A1:x.A0,...state(x.rs,ks)}));
        let err=0n,all=0n,nontrivial=0n,diff=0n,approxErr=0n,physical=0n;
        for(const v of values){const count=BigInt(D.filter(d=>v.t%d===0).length);physical+=abs(v.m)*count*v.major;approxErr+=abs(v.m)*count*(v.total-v.exact);ok(count<=2n**BigInt(v.ps.length),"marked divisor multiplicity");}
        for(const d of D){
          const b=a=>values.reduce((s,v)=>s+(v.t%(a*d)===0?v.m:0n),0n);
          let rough=0n,approx=0n;for(const v of values)if(v.t%d===0){rough+=v.m*v.exact;approx+=v.m*v.total}
          let exp=0n;for(const a of coeff){let x=b(a.d);exp+=a.s*x;if(d*a.d>1)all+=abs(x);if(a.d>1)nontrivial+=abs(x)}
          ok(approx===exp,"marginal expansion");out.marginalExpansion++;
          err+=abs(approx-rough);diff+=abs(rough-b(1));
        }
        const l1= D.filter(d=>d>1).reduce((s,d)=>s+abs(values.reduce((q,v)=>q+(v.t%d===0?v.m*v.exact:0n),0n)),0n);
        ok(err<=approxErr&&approxErr<=physical,"absolute error");
        ok(diff<=nontrivial+err&&l1<=all+err,"L1");out.l1Bounds+=2;
      }
    }
  }
  for(let K=1;K<=50;K++)for(let J=0;J<=25;J++){
    let s=0n,den=2n**BigInt(J);
    for(let i=0;i<=J;i++)s+=BigInt(2*(K+i)+1)*2n**BigInt(J-i);
    ok(s<=BigInt(4*K+6)*den,"support budget");out.rationalBudgets++;
  }
  return out;
}
console.log(JSON.stringify(run()));
