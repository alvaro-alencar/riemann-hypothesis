function run(){
  const N=16384, P=[2,3,5,7,11,13,17,19], M=1<<P.length;
  const spf=new Int32Array(N+1), mu=new Int8Array(N+1), lam=new Int8Array(N+1), wt=new Int32Array(N+1), om=new Int8Array(N+1), pat=new Int16Array(N+1);
  const div=Array.from({length:N+1},()=>[]);
  for(let p=2;p<=N;p++) if(!spf[p]) for(let t=p;t<=N;t+=p) if(!spf[t])spf[t]=p;
  mu[1]=lam[1]=1;
  for(let t=2;t<=N;t++){const p=spf[t],s=t/p,i=P.indexOf(p);mu[t]=s%p===0?0:-mu[s];lam[t]=-lam[s];wt[t]=wt[s]+1+p%13;om[t]=om[s]+(s%p!==0?1:0);pat[t]=pat[s]|(i<0?0:1<<i);}
  for(let d=1;d<=N;d++)for(let t=d;t<=N;t+=d)div[t].push(d);
  const pc=Array(M).fill(0), prod=Array(M).fill(1);
  for(let s=1;s<M;s++){const bit=s&-s;pc[s]=pc[s^bit]+1;prod[s]=prod[s^bit]*P[Math.log2(bit)];}
  const abs=x=>x<0n?-x:x, gcd=(a,b)=>{while(b){[a,b]=[b,a%b];}return a;};
  const ck=(b,m)=>{if(!b)throw Error(m);};
  const vec=()=>Array(M).fill(0n);
  let windows=0, marginals=0, inversion=0, truncation=0, aggregates=0, union=0, projections=0;
  for(let n=5;n<=125;n+=3){
    const X=n*n,H=2*n+1, rows=[];
    for(let t=X+1;t<X+H;t++){
      let a0=0,a1=0;
      for(const d of div[t])if(d<=n){a0+=lam[d];a1+=lam[d]*(wt[t]-2*wt[d]);}
      if(mu[t]&&lam[t]===-1&&spf[t]!==t){ck(a1===0,"odd projection");projections++;}
      const h=BigInt(t-X), W=h*h*BigInt(H-(t-X))**2n;
      rows.push({t,s:pat[t],W, a:[BigInt(a0),BigInt(a1)]});
    }
    windows++;
    for(let k=1;k<=4;k++){
      const exceptional=rows.filter(r=>pc[r.s]>k).length;
      let sum=0;
      for(let s=1;s<M;s++)if(pc[s]===k){
        const d=prod[s]; ck(d<=19**k,"support");
        const cnt=Math.floor((X+H-1)/d)-Math.floor(X/d);
        ck(cnt===rows.filter(r=>r.t%d===0).length,"multiple count");
        ck(cnt*d<=H+d,"floor upper");sum+=cnt;union++;
      }
      ck(exceptional<=sum,"union");
    }
    for(const Q of [1,6,35])for(let j=0;j<=1;j++){
      const R=rows.filter(r=>mu[r.t]&&gcd(r.t,Q)===1), mass=vec(), B=vec();
      for(const r of R){
        const v=r.W*r.a[j];mass[r.s]+=v;
        for(let s=r.s;;s=(s-1)&r.s){B[s]+=v;if(!s)break;}
      }
      for(let s=0;s<M;s++){
        let x=0n;for(let u=0;u<M;u++)if((u&s)===s)x+=mass[u];
        ck(x===B[s],"marginal");marginals++;
      }
      const Flist=[Array.from({length:M},(_,s)=>s===0?1n:0n),mass.map((v,s)=>s===0?0n:v<0n?-1n:1n),Array.from({length:M},(_,s)=>BigInt((s*17+n*13+Q+j)%3-1))];
      for(let f=0;f<Flist.length;f++){
        const F=Flist[f], alpha=vec();
        for(let s=0;s<M;s++){
          for(let u=s;;u=(u-1)&s){alpha[s]+=((pc[s]-pc[u])%2?-1n:1n)*F[u];if(!u)break;}
          ck(abs(alpha[s])<=2n**BigInt(pc[s]),"coefficient");inversion++;
        }
        let full=0n;for(let s=0;s<M;s++)full+=F[s]*mass[s];
        ck(full===alpha.reduce((a,v,s)=>a+v*B[s],0n),"full aggregate");
        if(f===1)ck(full===mass.slice(1).reduce((a,v)=>a+abs(v),0n),"L1 dual");
        for(let k=1;k<=4;k++){
          const T=vec();
          for(let s=0;s<M;s++){
            for(let u=s;;u=(u-1)&s){if(pc[u]<=k)T[s]+=alpha[u];if(!u)break;}
            if(pc[s]<=k)ck(T[s]===F[s],"exact truncation");
            ck(abs(T[s]-F[s])<=(pc[s]>k?2n*3n**BigInt(pc[s]):0n),"remainder");truncation++;
          }
          let a=0n,b=0n,err=0n;
          for(let s=0;s<M;s++)if(pc[s]<=k)a+=alpha[s]*B[s];
          for(const r of R){b+=r.W*r.a[j]*T[r.s];if(pc[r.s]>k)err+=abs(r.W*r.a[j])*2n*3n**BigInt(pc[r.s]);}
          ck(a===b&&abs(full-a)<=err,"weighted remainder");aggregates++;
        }
      }
    }
  }
  return {windows,marginals,inversion,truncation,aggregates,union,projections};
}
console.log(JSON.stringify(run()));
