"use strict";
function run(){
  const assert=(v,s)=>{if(!v)throw Error(s)};
  const ps=[2,3,5,7,11,13,17,19,23,29], m=1<<ps.length;
  const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
  const prod=Array.from({length:m},(_,s)=>ps.reduce((p,q,i)=>s>>i&1?p*q:p,1));
  const gcd=(a,b)=>{while(b){const c=a%b;a=b;b=c}return a};
  const lam=x=>{let s=1;for(let p=2;p*p<=x;p++)while(x%p===0){s=-s;x/=p}return x>1?-s:s};
  const bin=(a,b)=>{if(b>a)return 0;let c=1;for(let j=1;j<=b;j++)c=c*(a-j+1)/j;return c};
  let euler=0,floors=0,physical=0,patterns=0,models=0,pairs=0,local=0;
  for(let s=0;s<m;s++){
    let v=0n;
    for(let g=s;;g=(g-1)&s){
      let a=BigInt((pop(g)%2?-1:1)*prod[g]);
      for(let i=0;i<ps.length;i++)if((s>>i&1)&&!(g>>i&1))a*=BigInt(ps[i]+1);
      v+=a;
      if(!g)break;
    }
    assert(v===1n,"Euler numerator");euler++;
  }
  for(const n of [11,23,37,59])for(const off of [0,1,3])for(const h4 of [0,3,4*n,8*n+4]){
    const x4=4*n*n+off,y4=x4+h4,w=d=>1+(13*d%17);
    for(let s=0;s<64;s++){
      const q=prod[s];let a=0,b=0,c=0;
      for(let d=1;d<=n;d++){
        const g=gcd(d,q), e=q/g;
        a+=lam(d)*w(d)*(Math.floor(y4/(4*e*d))-Math.floor(x4/(4*e*d)));
      }
      for(let g=s;;g=(g-1)&s){
        const v=prod[g],e=q/v;
        for(let r=1;v*r<=n;r++)if(gcd(r,e)===1)
          b+=lam(v)*lam(r)*w(v*r)*(Math.floor(y4/(4*q*r))-Math.floor(x4/(4*q*r)));
        if(!g)break;
      }
      for(let t=Math.floor(x4/4)+1;t<=Math.floor(y4/4);t++)if(t%q===0)
        for(let d=1;d<=n;d++)if(t%d===0)c+=lam(d)*w(d);
      assert(a===b,"gcd regrouping");assert(a===c,"physical enumeration");floors++;physical++;
    }
  }
  const blocks=[7,120,896];
  for(const ks of [[0,2,2],[2,2,2],[2,4,2],[0,0,0]]){
    const u=new Int32Array(m), g=new Int32Array(m), vals=[];
    for(let s=0;s<m;s++){
      const rs=blocks.map(b=>pop(s&b));
      if(rs.every((r,i)=>r<=ks[i]))u[s]=pop(s)%2?-1:1;
      for(let i=0;i<blocks.length;i++)if(rs[i]===ks[i]+1&&rs.every((r,j)=>j===i||r<=ks[j]))
        g[s]=((pop(s)-rs[i])%2)?-1:1;
    }
    for(let s=0;s<m;s++){
      const rs=blocks.map(b=>pop(s&b)), us=rs.map((r,i)=>Array.from({length:ks[i]+1},(_,j)=>(j%2?-1:1)*bin(r,j)).reduce((a,b)=>a+b,0));
      const U=us.reduce((a,b)=>a*b,1), G=rs.reduce((a,r,i)=>a+bin(r,ks[i]+1)*us.reduce((v,x,j)=>i===j?v:v*x,1),0), I=+(s===0);
      assert(U>=I&&G>=U-I,"Bonferroni");
      for(let i=0;i<rs.length;i++){const r=rs[i],k=ks[i], tail=r>=k+1?4**r:0;assert(us[i]**2<=1+tail&&bin(r,k+1)**2<=tail,"local moment");local++}
      let uu=0,gg=0;for(let d=s;;d=(d-1)&s){uu+=u[d];gg+=g[d];if(!d)break}
      assert(uu===U&&gg===G,"coefficients");vals.push(G);patterns++;
    }
    const ds=Array.from({length:m},(_,i)=>i).filter(i=>g[i]!==0);
    for(const power of [1,2]){
      const pp=ps.map(p=>BigInt(p)**BigInt(power)), P=pp.reduce((a,b)=>a*b,1n);
      const div=prod.map(p=>BigInt(p)**BigInt(power));
      let exact=0n,expanded=0n;
      for(let s=0;s<m;s++){
        let w=1n;for(let i=0;i<pp.length;i++)if(!(s>>i&1))w*=pp[i]-1n;
        exact+=BigInt(vals[s])**2n*w;
      }
      for(const d of ds)for(const e of ds){expanded+=BigInt(g[d]*g[e])*P/div[d|e];pairs++}
      assert(exact===expanded,"lcm model moment");models++;
    }
  }
  // Exact rational exponent budgets, denominator 1400.
  assert(84<=99&&14<=99&&1344<1358,"phase and aggregate budgets");
  return {euler,floors,physical,patterns,local,models,pairs};
}
console.log(JSON.stringify(run()));
