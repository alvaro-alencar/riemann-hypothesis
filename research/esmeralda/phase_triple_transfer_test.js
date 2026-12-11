// Etapa 58. Node.js, sem dependências. Contagens exatas (inteiros < 2^53).
function run() {
  const L=4*1024*1024, spf=new Int32Array(L+1), primes=[];
  for(let p=2;p<=L;p++) if(!spf[p]) {
    primes.push(p); spf[p]=p;
    if(p*p<=L) for(let j=p*p;j<=L;j+=p) if(!spf[j]) spf[j]=p;
  }
  const w=u=>30*u*u*(1-u)*(1-u), assert=(v,m)=>{if(!v)throw Error(m);};
  const e=t=>[Math.cos(2*Math.PI*t),Math.sin(2*Math.PI*t)];
  const add=(a,b)=>{a[0]+=b[0];a[1]+=b[1];}, mag=a=>Math.hypot(...a);
  const modes=[1,2,3,4], out=[]; let tested=0, kernelChecks=0, partitionChecks=0, energyChecks=0;
  for(const N of [128,256,512,1024]) {
    const X=N*N, Y=4*X, c=.25, z=X**(c/2);
    const small=primes.filter(p=>p<2*N);
    let P=0,Pw=0,Pf=0,T=0,Tw=0,Tf=0,kept=0,boundary=0,cut=0, maxError=0;
    const sums=modes.map(()=>[0,0]), grouped=modes.map(()=>[0,0]), seen=new Set();
    for(let t=X+1;t<Y;t++) {
      const s=Math.sqrt(t), n=Math.floor(s), h=t-n*n,H=2*n+1,v=h/H,u=s-n;
      if(spf[t]===t){P++;Pw+=w(v);Pf+=w(u);}
      const p=spf[t], a=t/p,q=spf[a],r=a/q;
      if(!(p<q && q<r && spf[r]===r && r<p*q))continue;
      tested++;
      if(p>n**c){T++;Tw+=w(v);Tf+=w(u);}
      if((p>n**c)!==(p>z))cut++;
      const err=Math.abs(w(v)-w(u))*H;
      maxError=Math.max(maxError,err);assert(err<=15/4+1e-7,'kernel');kernelChecks++;
      if(p<=z)continue;
      const R=2**Math.floor(Math.log2(r));
      if(q>=R){boundary++;continue;}
      kept++;seen.add(t);modes.forEach((k,i)=>add(sums[i],e(k*s)));
    }
    // Enumeração independente por blocos e por cofator a=pq.
    let counted=0;
    for(let R=2;R<2*N;R*=2){
      const rr=small.filter(r=>r>=R&&r<2*R);
      if(!rr.length)continue;
      for(let i=0;i<small.length;i++){
        const p=small[i];if(p>=R)break;if(p<=z)continue;
        for(let j=i+1;j<small.length;j++){
          const q=small[j];if(q>=R)break;
          const a=p*q;if(a*R>=Y)break;
          for(const r of rr){const t=a*r;if(t<=X||t>=Y||r>=a)continue;
            assert(seen.delete(t),'grouped product duplicate or absent');
            counted++;partitionChecks++;modes.forEach((k,i)=>add(grouped[i],e(k*Math.sqrt(t))));
          }
        }
      }
    }
    assert(counted===kept&&seen.size===0,'partition');
    modes.forEach((k,i)=>assert(mag([sums[i][0]-grouped[i][0],sums[i][1]-grouped[i][1]])<1e-6,'mode'));
    // Expansão independente da energia em blocos pequenos, com restrições a>r, X<ar<4X.
    for(const R of [16,32,64]){
      const A=Math.floor(X/R);if(A>4096)continue;
      const rr=small.filter(r=>r>=R&&r<2*R);
      const lo=Math.floor(A/2),hi=4*A+4;
      for(const k of modes){
        let diag=0, expanded=0, energy=0;
        for(let a=lo;a<=hi;a++){
          const s=[0,0];for(const r of rr)if(a>r&&a*r>X&&a*r<Y){add(s,e(k*Math.sqrt(a*r)));diag++;}
          energy+=s[0]**2+s[1]**2;
        }
        expanded=diag;
        for(let i=0;i<rr.length;i++)for(let j=i+1;j<rr.length;j++){
          const r=rr[i],s=rr[j],l=Math.max(lo,r+1,s+1,Math.floor(X/r)+1,Math.floor(X/s)+1),
            h=Math.min(hi,Math.ceil(Y/r)-1,Math.ceil(Y/s)-1);
          for(let a=l;a<=h;a++)expanded+=2*Math.cos(2*Math.PI*k*(Math.sqrt(r)-Math.sqrt(s))*Math.sqrt(a));
        }
        assert(Math.abs(expanded-energy)<1e-6*Math.max(1,energy),'energy');energyChecks++;
      }
    }
    out.push({N,P,T,kept,boundary,cut,uniformRatio:2*T/P,smoothRatio:2*Tw/Pw,
      fractionalRatio:2*Tf/Pf,maxKernelErrorTimesH:maxError,
      retainedModeRatios:sums.map(s=>mag(s)/Math.max(1,kept))});
  }
  return {tested,kernelChecks,partitionChecks,energyChecks,out};
}
console.log(JSON.stringify(run(),null,2));
