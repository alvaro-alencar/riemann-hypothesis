'use strict';
// Exact finite checks: integer additive weights stand in for logarithms.
function run(){
  const ck=(x)=>{if(!x)throw Error("assertion failed")};
  let counts={windows:0,projectors:0,odd:0,patterns:0,witnesses:0,blockBudgets:0,bonfMasks:0};
  const max=400*400;const sp=new Int32Array(max+1),pr=[];
  for(let i=2;i<=max;i++){if(!sp[i]){sp[i]=i;pr.push(i)}for(const p of pr){if(p>sp[i]||i*p>max)break;sp[i*p]=p}}
  function fac(t){let f=[];while(t>1){let p=sp[t];f.push(p);t/=p}return f}
  function subs(f){let s=[[1,0,1]];for(const p of f)s=s.concat(s.map(([d,w,l])=>[d*p,w+p,-l]));return s}
  for(let n=20;n<400;n+=3){counts.windows++;const H=2*n+1;let direct=new Map(),projected=new Map();
    for(let t=n*n+1;t<(n+1)*(n+1);t++){let f=fac(t);if(f.length<2||new Set(f).size!==f.length)continue;
      let [p,q]=f,Y=q*q,ds=f.filter(r=>r<=Y),d=ds.reduce((a,b)=>a*b,1),m=ds.slice(2),rs=f.slice(ds.length);
      let w=f.reduce((a,b)=>a+b,0),A=0n;
      for(const [_,u,l] of subs(f))if(2*u<w)A+=BigInt(l*(w-2*u));
      let M=m.reduce((a,b)=>a+b,0),R=rs.reduce((a,b)=>a+b,0),B=0n;
      for(const [_,c,lc] of subs(m))for(const [__,u,lu] of subs(rs)){
        let tau=Math.max(0,Math.min(2*p,p+q-Math.abs(2*c+2*u-M-R)));
        B+=BigInt(lc*lu*tau);
      }
      let even=f.length%2===0;ck(B===(even?A:0n));counts.projectors++;if(!even)counts.odd++;
      let j=BigInt(t-n*n),W=30n*j*j*(BigInt(H)-j)**2n;
      let key=d;direct.set(key,(direct.get(key)||0n)+(even?W*A:0n));projected.set(key,(projected.get(key)||0n)+W*B);
    }
    for(const [d,a] of direct){ck(a===projected.get(d));counts.patterns++}
  }
  for(const q of [3,5,7,11,13,17,19]){
    let Y=BigInt(q*q),R=Y*Y,rs=pr.filter(p=>p>q&&p<=q*q).slice(0,12);
    for(const p of pr.filter(p=>p<q))for(let mask=0;mask<2**rs.length;mask++){
      let f=BigInt(p*q),d=f,chosen=rs.filter((_,i)=>mask>>i&1);
      for(const r of chosen)d*=BigInt(r);if(d<=R)continue;
      ck(f<=R/Y);for(const r of chosen){if(f>R/Y)break;f*=BigInt(r)}
      ck(f>R/Y&&f<=R&&d%f===0n);counts.witnesses++;
    }
    const blocks=[];
    for(const r of pr.filter(p=>p<=q*q)){let a=BigInt(r),j=0;while(a*a<=Y){a*=a;j++}(blocks[j]??=[]).push(r)}
    for(let k0=2;k0<=12;k0+=2){let prod=1n;for(let j=0;j<blocks.length;j++)for(const r of (blocks[j]||[]).slice(-(k0+2*j)))prod*=BigInt(r);
      ck(prod<=Y**BigInt(2*k0+4));counts.blockBudgets++;
    }
  }
  function bin(n,k){if(k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
  for(let r=0;r<=12;r++)for(let s=0;s<=12;s++)for(let v=0;v<=12;v++)for(let k0=2;k0<=8;k0+=2){
    let rr=[r,s,v],P=rr.map((r,j)=>{let a=0n;for(let i=0;i<=k0+2*j;i++)a+=(i%2?-1n:1n)*bin(r,i);return a});
    let A=P.reduce((a,b)=>a*b,1n),I=rr.every(x=>!x)?1n:0n,B=rr.reduce((a,r,j)=>a+bin(r,k0+2*j)*P.reduce((p,x,i)=>i===j?p:p*x,1n),0n);
    ck(A-I>=0n&&A-I<=B);counts.bonfMasks++;
  }
  return counts;
}
const a=run(), b=run(); if(JSON.stringify(a)!==JSON.stringify(b)) throw Error('nonreproducible'); console.log(JSON.stringify(a));
