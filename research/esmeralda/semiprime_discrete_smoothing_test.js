"use strict";
function run() {
  const maxN=512, lim=4*maxN*maxN+1000, spf=new Int32Array(lim+1), pi=new Int32Array(lim+1), primes=[];
  for(let i=2;i<=lim;i++){if(!spf[i]){spf[i]=i;primes.push(i);if(i*i<=lim)for(let j=i*i;j<=lim;j+=i)if(!spf[j])spf[j]=i;}pi[i]=pi[i-1]+(spf[i]===i?1:0);}
  const assert=(c,m)=>{if(!c)throw Error(m);};
  function num(t,n){const H=2*n+1,i=t-n*n;if(i<=0||i>=H)return 0n;return 30n*BigInt(i)**2n*BigInt(H-i)**2n;}
  let checks=0, partitions=0, pairChecks=0, factorChecks=0; const results=[];
  for(const N of [32,64,128,256,512]){
    const c=11/13,cut=Math.floor(N**c),ps=primes.filter(p=>p<=cut),last=new Map();
    let l1=0, mass=0, full=0, tail=0, count=0;
    for(let n=N;n<2*N;n++){
      const H=2*n+1, X=n*n,B=(n+1)**2, H4=Number(BigInt(H)**4n);let u=0, v=0, predicted=0;
      for(const p of ps){
        const h=Math.max(1,Math.floor(N**.94/p)),lo=Math.floor(X/p)+1,hi=Math.ceil(B/p)-1;
        let S=0n,M=0n,T=0n,pc=0;
        if(lo<=hi){assert((last.get(p)??-1)<lo,"overlapping supports");last.set(p,hi);partitions++;}
        for(let x=lo;x<=hi;x++){const w=num(p*x,n);if(spf[x]===x&&x>=2){S+=w;pairChecks++;}M+=w*BigInt(pi[x+h]-pi[x]);}
        for(let q=lo;q<=hi+h;q++)if(q>=2&&spf[q]===q){pc++;for(let j=1;j<=h;j++)T+=num(p*(q-j),n);}
        assert(M===T,"discrete Fubini");
        const diff=BigInt(h)*S-M,abs=diff<0n?-diff:diff;
        const bound=15n*BigInt(p)*BigInt(H)**3n*BigInt(pc)*BigInt(h)*BigInt(h+1)/2n;
        assert(abs<=bound,"smoothing inequality");checks++;
        u+=2*Math.log(p)*Number(S)/H4/H;
        predicted+=2*Math.log(p)/(p*Math.log(X/p));
      }
      for(let t=X+1;t<B;t++){let p=spf[t],q=t/p;if(q>p&&spf[q]===q){const w=2*Math.log(p)*Number(num(t,n))/H4/H;v+=w;if(p<=cut){factorChecks++;count++;}}}
      let independent=0;for(let t=X+1;t<B;t++){let p=spf[t],q=t/p;if(p<=cut&&q>p&&spf[q]===q)independent+=2*Math.log(p)*Number(num(t,n))/H4/H;}
      assert(Math.abs(independent-u)<1e-10,"factor enumeration");l1+=Math.abs(u-predicted);mass+=u;full+=v;tail+=v-u;
    }
    results.push({N,cut,pairs:count,meanPartial:mass/N,meanFull:full/N,meanTail:tail/N,meanAbsError:l1/N});
  }
  const base=2*Math.log(26/15),rem=2*Math.log(15/13);
  return {checks,partitions,pairChecks,factorChecks,base,rem,tailDensityAt2:rem/(2-base),results};
}
console.log(JSON.stringify(run(),null,2));
