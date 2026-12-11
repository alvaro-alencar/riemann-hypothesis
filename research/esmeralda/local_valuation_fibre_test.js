function run(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const primes=[];const lim=513*513;
 const spf=new Int32Array(lim+1);
 for(let i=2;i<=lim;i++){if(!spf[i]){spf[i]=i;primes.push(i);if(i*i<=lim)for(let j=i*i;j<=lim;j+=i)if(!spf[j])spf[j]=i;}}
 const factor=t=>{const fs=[];while(t>1){const p=spf[t];let e=0;while(t%p===0){e++;t/=p;}fs.push([p,e]);}return fs;};
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 const wt=p=>BigInt(Math.floor(Math.log2(p))+1);
 const calc=(t,fs)=>{
  const L=fs.reduce((s,[p,e])=>s+BigInt(e)*wt(p),0n);
  let A=0n,A0=0n,real=0;
  function walk(i,d,s,l,lr){
   if(i===fs.length){if(d*d<t){A+=BigInt(s)*(L-2n*l);A0+=BigInt(s);real+=s*(Math.log(t)-2*lr);}return;}
   const [p,e]=fs[i];for(let j=0,m=1;j<=e;j++,m*=p)walk(i+1,d*m,s*(j%2?-1:1),l+BigInt(j)*wt(p),lr+j*Math.log(p));
  }walk(0,1,1,0n,0);
  return {A,A0,real,L};
 };
 const add=(m,k,x)=>m.set(k,(m.get(k)||0n)+x);
 let windows=0,cases=0,feasible=0,infeasible=0,signatures=0,moduli=0,parity=0,folds=0,optimal=0,realFeasible=0,realMax=0,realMin=Infinity;
 for(let n=32;n<=512;n+=4){
  const X=n*n,H=2*n+1,rows=[];
  for(let t=X+1;t<X+H;t++){
   const fs=factor(t),{A,A0,real,L}=calc(t,fs), sf=fs.every(([,e])=>e===1),even=fs.reduce((s,[,e])=>s+e,0)%2===0,prime=fs.length===1&&sf;
   const h=BigInt(t-X),W=h*h*(BigInt(H)-h)**2n;
   if(sf&&even){assert(A0===0n,"even A0");parity++;}
   if(sf&&!even){assert(A===(prime?L:0n),"odd A");parity++;}
   let R=0n;
   if(!sf&&!even){const odd=fs.filter(([,e])=>e%2===1);if(odd.length===1){const [p,e]=odd[0];R=BigInt((e+1)/2)*wt(p);if(fs.length===1)R-=wt(p);}}
   rows.push({t,fs,A,A0,real,sf,even,prime,W,R}); 
  }
  windows++;
  for(const z of [2,3,5,7,11]){
   cases++;
   const ps=primes.filter(p=>p<=z);
   const sig=r=>ps.map(p=>r.fs.find(([q])=>p===q)?.[1]||0).join(",");
   const rough=r=>r.fs[0][0]>z;
   const donor=r=>r.sf&&r.even&&rough(r)&&r.A>0n;
   const S=rows.filter(r=>r.prime).reduce((s,r)=>s+r.W*r.A,0n);
   const P=rows.filter(donor).reduce((s,r)=>s+r.W*r.A,0n);
   const Sr=rows.filter(r=>r.prime).reduce((s,r)=>s+Number(r.W)*r.real,0);
   const Pr=rows.filter(r=>r.sf&&r.even&&rough(r)&&r.real>0).reduce((s,r)=>s+Number(r.W)*r.real,0);
   if(Pr>0){realFeasible++;const b=1+Sr/Pr;realMax=Math.max(realMax,b);realMin=Math.min(realMin,b);}
   if(P===0n){if(S>0n){infeasible++;continue;}}
   feasible++;
   const D=P||1n,coef=r=>r.prime?0n:donor(r)?D+S:D;
   const before=new Map(),after=new Map(),bsf=new Map(),asf=new Map(),count=new Map(),cnt2=new Map();
   for(const r of rows){
    const k=sig(r),b=coef(r),a=r.A*r.W;
    add(before,k,D*a);add(after,k,b*a);
    if(r.sf){add(bsf,k,D*a);add(asf,k,b*a);}
    add(count,k,D*r.A0*r.W);add(cnt2,k,b*r.A0*r.W);
    assert(b>=0n,"positive weights");assert(r.R*(b-D)===0n,"squarefold retained");folds++;
   }
   for(const [k,v] of before){assert(after.get(k)===v,"all valuations A");assert((asf.get(k)||0n)===(bsf.get(k)||0n),"all valuations F");signatures++;}
   const key=ps.map(()=>0).join(",");
   const primeCount=rows.filter(r=>r.prime).reduce((s,r)=>s+r.W,0n);
   for(const [k,v] of count)assert(cnt2.get(k)-v===(k===key?-D*primeCount:0n),"A0 change");
   for(let q=1;q<=64;q++){
    if(factor(q).some(([p])=>p>z))continue;
    let a=0n,b=0n;
    for(const r of rows)if(gcd(r.t,q)===1){a+=D*r.W*r.A;b+=coef(r)*r.W*r.A;}
    assert(a===b,"smooth modulus");moduli++;
   }
   if(S>0n){assert((D+S-1n-D)*P<D*S,"strictly smaller multiplier fails");optimal++;}
  }
 }
 return {windows,cases,feasible,infeasible,signatures,moduli,parity,folds,optimal,realFeasible,realMin,realMax};
}
console.log(JSON.stringify(run(),null,2));
