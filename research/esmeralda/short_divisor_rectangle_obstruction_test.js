function run(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 function primes(N){const a=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!a[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)a[j]=1;}return p;}
 const rows=[];let floorChecks=0,pairChecks=0,windowChecks=0,geomChecks=0,blockChecks=0;const exactExamples=[];
 for(const N of [256,1024,4096,8192]){
  const pp=primes(N),P=pp.filter(p=>p>N**.25&&p<=N**.30),Q=pp.filter(q=>q>N/2);
  assert(P.length>0&&Q.length>0,"nonempty");
  const good=new Uint32Array(N),recip=new Float64Array(N);
  let bad=0,global=0,visits=0;
  for(const q of Q){
   const counts=new Uint16Array(N);
   for(const p of P){
    const d=p*q;
    assert(d>2*N&&BigInt(d)**3n<=BigInt(N)**4n&&p<q,"geometry at finite diagnostic bands");geomChecks++;
    const end=4*N*N,first=Math.floor(N*N/d)+1;
    const last=Math.floor((end-1)/d);global+=Math.max(0,last-first+1);
    for(let j=first;j<=last;j++){
     const t=d*j,n=Math.floor(Math.sqrt(t));
     if(t===n*n)continue;
     assert(n>=N&&n<2*N&&t<(n+1)**2,"window index");counts[n-N]++;visits++;
    }
   }
   for(let i=0;i<N;i++){
    const n=N+i;let c=0;
    for(const p of P){const d=p*q;c+=Math.floor(((n+1)**2-1)/d)-Math.floor(n*n/d);floorChecks++;}
    assert(c===counts[i],"enumeration versus floor sums");pairChecks++;
    if(c===0){good[i]++;recip[i]+=1/(q+1);}
    else bad++;
   }
  }
  assert(bad<=visits&&visits<=global,"union bound and block");blockChecks++;
  let half=0,maxScaled=0,minHalf=Infinity;const sumP=P.reduce((s,p)=>s+1/(p+1),0);
  for(let i=0;i<N;i++){
   const n=N+i;
   const scaled=6/(Math.PI*Math.PI)*sumP*recip[i]*Math.log(n);
   if(2*good[i]>=Q.length){half++;minHalf=Math.min(minHalf,scaled);assert(recip[i]+1e-14>=Q.length/(2*(N+1)),"lower density");windowChecks++;}
   maxScaled=Math.max(maxScaled,scaled);
  }
  assert((N-half)*Q.length<=2*bad,"Markov integer check");blockChecks++;
  const i=good.indexOf(Math.max(...good)),n=N+i;
  const selected=Q.filter(q=>P.every(p=>Math.floor(((n+1)**2-1)/(p*q))===Math.floor(n*n/(p*q))));
  assert(selected.length===good[i],"independent mask for example");blockChecks++;
  if(N===256)exactExamples.push({n,P,selected});
  rows.push({N,P,Q:Q.length,bad,visits,global,half,badFraction:bad/(N*Q.length),halfFraction:half/N,minHalf:Number.isFinite(minHalf)?minHalf:null,maxScaled});
 }
 return {floorChecks,pairChecks,windowChecks,geomChecks,blockChecks,rows,exactExamples};
}
console.log(JSON.stringify(run(),null,2));
