function run(){
  const assert=(x,m)=>{if(!x)throw Error(m)};
  const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
  const lim=1024*1024,spf=new Int32Array(lim+1),primes=[];
  for(let p=2;p<=lim;p++)if(!spf[p]){spf[p]=p;primes.push(p);if(p*p<=lim)for(let j=p*p;j<=lim;j+=p)if(!spf[j])spf[j]=p;}
  const fac=t=>{let a=[];while(t>1){const p=spf[t];let e=0;while(t%p===0){t/=p;e++;}a.push([p,e]);}return a};
  const L=p=>BigInt(1+(p%31));
  const von=t=>{if(t<2)return 0n;const f=fac(t);return f.length===1?L(f[0][0]):0n};
  const wNum=(n,t)=>{const r=BigInt(t-n*n),s=BigInt((n+1)*(n+1)-t);return 30n*r*r*s*s};
  const w=(n,t)=>{let x=(t-n*n)/(2*n+1);return 30*x*x*(1-x)*(1-x)};
  const qs=[1,2,6,30,210];let points=0,windowIdentities=0,squarefoldIdentities=0;
  for(let n=2;n<=96;n++){
    const X=n*n,b=(n+1)*(n+1),acc=qs.map(()=>({A:0n,E:0n,O:0n,F:0n,Fp:0n,P:0n,S:0n,R:0n}));
    for(let t=X+1;t<b;t++){
      const f=fac(t),total=f.reduce((s,[p,e])=>s+BigInt(e)*L(p),0n),par=f.reduce((s,[,e])=>s+e,0)%2;
      let A=0n;function rec(i,d,logd,sgn){if(i===f.length){if(d<=n)A+=BigInt(sgn)*(total-2n*logd);return;}let [p,e]=f[i],v=1;for(let j=0;j<=e;j++){rec(i+1,d*v,logd+BigInt(j)*L(p),sgn*(j%2?-1:1));v*=p;}}rec(0,1,0n,1);
      let odd=0n;for(let a=1;a*a<=t;a++)if(t%(a*a)===0)odd+=von(t/(a*a));
      assert((par?A:0n)===odd,"odd folding");
      const sf=f.every(([,e])=>e===1),prime=spf[t]===t,W=wNum(n,t);
      for(let i=0;i<qs.length;i++)if(gcd(t,qs[i])===1){
        let v=acc[i];v.A+=W*A;v.E+=W*(par?0n:A);v.O+=W*odd;v.S+=W*von(t);v.R+=W*(odd-von(t));
        if(sf){v.F+=W*A;v.Fp+=W*(par?0n:2n*A);if(prime)v.P+=W*L(t);}
      }
      points++;
    }
    for(let i=0;i<qs.length;i++){
      const Q=qs[i],v=acc[i];let direct=0n;
      for(let a=2;a<=n;a++)if(gcd(a,Q)===1)for(let m=Math.floor(X/(a*a))+1;a*a*m<b;m++)if(gcd(m,Q)===1)direct+=von(m)*wNum(n,a*a*m);
      assert(direct===v.R,"independent square fold");squarefoldIdentities++;
      assert(v.A===v.E+v.S+v.R&&v.O===v.S+v.R&&v.Fp===2n*(v.F-v.P),"window parity");windowIdentities++;
    }
  }
  function primitive(n,t){
    const H=BigInt(2*n+1),r=BigInt(Math.max(0,Math.min(2*n+1,t-n*n)));
    return 10n*r**3n*H**2n-15n*r**4n*H+6n*r**5n;
  }
  let fubini=0;
  for(let n=8;n<=48;n++)for(let a=1;a<=Math.min(n,7);a++)for(let B of [1,3,7]){
    const X=n*n,b=(n+1)*(n+1),a2=a*a,ps=primes.filter(p=>a2*p>X-B&&a2*p<b);
    let direct=0n,sliding=0n;
    for(const p of ps)direct+=L(p)*(primitive(n,a2*p+B)-primitive(n,a2*p));
    for(let k=X;k<b;k++){
      let count=0n;for(const p of ps)if(k-B<a2*p&&a2*p<=k)count+=L(p);
      sliding+=count*(primitive(n,k+1)-primitive(n,k));
    }
    assert(direct===sliding,"Fubini with integer integrals");fubini++;
  }
  let tails=0;
  for(let n=3;n<=256;n++)for(let A of [1,2,Math.floor(Math.cbrt(n))]){
    const Y=Math.floor(n**(2/3)),X=n*n,b=(n+1)*(n+1),H=2*n+1;let pairs=0;
    for(let a=A+1;a<=n;a++)pairs+=Math.floor((b-1)/(a*a))-Math.floor(X/(a*a));
    assert(A*pairs<=H+A*(Y+Math.floor((b-1)/((Y+1)*(Y+1)))),"tail representations");
    tails++;
  }
  const pp=new Float64Array(lim+1);
  for(const p of primes){for(let t=p;t<=lim;){pp[t]=Math.log(p);if(t>lim/p)break;t*=p;}}
  const table=[];
  for(const N of [64,128,256,512]){
    const Qs=[1,30,210],stats=Qs.map(Q=>({Q,meanR:0,sqR:0,maxR:0,sqS:0}));
    for(let n=N;n<2*N;n++){
      const X=n*n,b=(n+1)*(n+1),H=2*n+1;
      for(const s of stats){
        const Q=s.Q, C=Math.PI*Math.PI/6*fac(Q).reduce((v,[p])=>v*(1-1/(p*p)),1);let S=0,R=0;
        for(let a=1;a<=n;a++)if(gcd(a,Q)===1)for(let m=Math.floor(X/(a*a))+1;a*a*m<b;m++)if(pp[m]&&gcd(m,Q)===1){
          const v=pp[m]*w(n,a*a*m)/H;if(a===1)S+=v;else R+=v;
        }
        const e=R-(C-1);s.meanR+=R;s.sqR+=e*e;s.maxR=Math.max(s.maxR,Math.abs(e));s.sqS+=(S-1)**2;
      }
    }
    for(const s of stats)table.push({N,Q:s.Q,meanR:s.meanR/N,rmsR:Math.sqrt(s.sqR/N),maxR:s.maxR,rmsS:Math.sqrt(s.sqS/N)});
  }
  return {groups:4,points,windowIdentities,squarefoldIdentities,fubini,tails,windows:960,table};
}
console.log(JSON.stringify(run(), null, 2));
