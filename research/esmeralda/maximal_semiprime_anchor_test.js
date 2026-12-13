function run(){
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const ns=[32,64,128,256,512], M=1024**2;
  const spf=new Int32Array(M+1);for(let p=2;p<=M;p++)if(!spf[p]){spf[p]=p;if(p*p<=M)for(let t=p*p;t<=M;t+=p)if(!spf[t])spf[t]=p;}
  const mangoldt=new Float64Array(M+1);for(let p=2;p<=M;p++)if(spf[p]===p)for(let t=p;t<=M;t*=p)mangoldt[t]=Math.log(p);
  const C=c=>2*Math.log(2/(2-c));
  const W=(n,t)=>{let v=(t-n*n)/(2*n+1);return 30*v*v*(1-v)*(1-v)};
  let exactPrefixes=0, exactEnergy=0, windows=0, physicalPrefixes=0, powerChecks=0, gridChecks=0, momentChecks=0, maxResidual=0;
  let seed=123456789;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
  for(let J=0;J<=9;J++){const m=1<<J;for(let trial=0;trial<12;trial++){
    const a=Array.from({length:m},()=>BigInt(rand()%2001)-1000n);
    const pre=[0n];for(const v of a)pre.push(pre.at(-1)+v);
    const abs=x=>x<0n?-x:x;let energy=0n,sumMax=0n;
    for(let lev=0;lev<=J;lev++){let sz=m>>lev,mx=0n;for(let k=0;k<m;k+=sz){let s=abs(pre[k+sz]-pre[k]);if(s>mx)mx=s;}sumMax+=mx;energy+=mx*mx;}
    for(let k=0;k<=m;k++){
      let j=0,s=0n;for(let lev=0;lev<=J;lev++){const sz=m>>lev;if(k-j>=sz){s+=pre[j+sz]-pre[j];j+=sz;}}
      check(j===k&&s===pre[k],"binary prefix");check(abs(s)<=sumMax,"max prefix");check(s*s<=BigInt(J+1)*energy,"energy");exactPrefixes++;
    }exactEnergy++;
  }}
  const rows=[];
  for(const N of ns){
    const L=Math.log(N),D=Math.floor(N/L),J=6,m=1<<J;
    const primes=[];for(let p=2;p<=D;p++)if(spf[p]===p)primes.push(p);
    const bucket=p=>Math.max(0,Math.min(m-1,Math.ceil(m*Math.log(p)/L)-1));
    let errFull=0,errTrunc=0,errMax=0,firstMoment=0,semi=0;
    for(let n=N;n<2*N;n++){
      windows++;let H=2*n+1,X=n*n,Y=(n+1)**2;
      const physical=new Map(),conv=new Map(),pow=new Map(),mismatch=new Map();
      for(let t=X+1;t<Y;t++){
        let p=spf[t],q=t/p;if(q>p&&spf[q]===q){physical.set(p,(physical.get(p)||0)+2*Math.log(p)*W(n,t)/H);semi++;}
        let z=t;while(z>1){const r=spf[z];while(z%r===0)z/=r;
          if(r>D)continue;
          const v=t/r;if(mangoldt[v]===0)continue;
          const coeff=2*Math.log(r)/(2*Math.log(n)-Math.log(r)),value=coeff*mangoldt[v]*W(n,t)/H;
          conv.set(r,(conv.get(r)||0)+value);
          if(spf[v]===v){check(v>r,"small factor unique");mismatch.set(r,(mismatch.get(r)||0)+value-2*Math.log(r)*W(n,t)/H);}
          else pow.set(r,(pow.get(r)||0)+value);
        }
      }
      const bins=new Float64Array(m),raw=new Float64Array(m),vals=[];
      let prefixActual=0,prefixConv=0,prefixPower=0,prefixMismatch=0,prefixCenter=0;
      for(const p of primes){
        const coeff=2*Math.log(p)/(2*Math.log(n)-Math.log(p));
        const a=physical.get(p)||0,b=conv.get(p)||0,z=pow.get(p)||0,e=mismatch.get(p)||0;
        prefixActual+=a;prefixConv+=b;prefixPower+=z;prefixMismatch+=e;prefixCenter+=coeff/p;
        const err=Math.abs(prefixConv-prefixActual-prefixPower-prefixMismatch);
        maxResidual=Math.max(maxResidual,err);check(err<2e-12,"dilation prefix");powerChecks++;
        const k=bucket(p);bins[k]+=b-coeff/p;raw[k]+=a;vals.push({p,a,e:b-coeff/p});
      }
      const pre=[0],pr=[0];for(let k=0;k<m;k++){pre.push(pre.at(-1)+bins[k]);pr.push(pr.at(-1)+raw[k]);}
      let maxPrefix=0,maxGrid=0,levelSum=0;
      for(let lev=0;lev<=J;lev++){const sz=m>>lev;let mx=0;for(let k=0;k<m;k+=sz)mx=Math.max(mx,Math.abs(pre[k+sz]-pre[k]));levelSum+=mx;}
      const model=s=>C(Math.min(s*L,Math.log(D))/Math.log(n));
      for(let k=0;k<=m;k++){
        maxPrefix=Math.max(maxPrefix,Math.abs(pre[k]));maxGrid=Math.max(maxGrid,Math.abs(pr[k]-model(k/m)));
        const direct=vals.filter(v=>Math.log(v.p)/L<=k/m).reduce((a,v)=>[a[0]+v.e,a[1]+v.a],[0,0]);
        check(Math.abs(pre[k]-direct[0])<2e-12&&Math.abs(pr[k]-direct[1])<2e-12,"grid identity");gridChecks++;
      }
      check(maxPrefix<=levelSum+2e-12,"dyadic physical max");
      let actual=0,all=0,fullSup=0,weighted=0,cdfInt=0,weighted2=0,cdfInt2=0;
      for(const [p,v] of [...physical].sort((a,b)=>a[0]-b[0])){
        const c=Math.log(p)/Math.log(n);fullSup=Math.max(fullSup,Math.abs(all-C(c)));all+=v;fullSup=Math.max(fullSup,Math.abs(all-C(c)));
        weighted+=c*v;cdfInt+=(1-c)*v;weighted2+=c*c*v;cdfInt2+=(1-c*c)*v;
        if(p<=D){
          const s=Math.log(p)/L;check(Math.abs(actual-model(s))<=maxGrid+2/m+2e-12,"monotone left");
          actual+=v;check(Math.abs(actual-model(s))<=maxGrid+2/m+2e-12,"monotone right");physicalPrefixes+=2;
        }
      }
      check(Math.abs(weighted-(all-cdfInt))<2e-12&&Math.abs(weighted2-(all-cdfInt2))<2e-12,"integration by parts atom");momentChecks+=2;
      fullSup=Math.max(fullSup,Math.abs(all-C(1)));
      errFull+=(all-C(1))**2;errTrunc+=(prefixConv-prefixCenter)**2;errMax+=fullSup**2;firstMoment+=weighted;
    }
    rows.push({N,D,semiprimes:semi,rmsTotal:Math.sqrt(errFull/N),rmsTruncatedDilation:Math.sqrt(errTrunc/N),rmsUniformCDF:Math.sqrt(errMax/N),meanLogMoment:firstMoment/N});
  }
  return {exactPrefixes,exactEnergy,windows,physicalPrefixes,powerChecks,gridChecks,momentChecks,maxResidual,rows};
}
console.log(JSON.stringify(run(),null,2));
