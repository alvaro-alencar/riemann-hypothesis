function run(){
 const assert=(x,s)=>{if(!x)throw Error(s)},M=129600,spf=new Int32Array(M+1),mu=new Int8Array(M+1),lam=new Int8Array(M+1),ps=[];
 mu[1]=lam[1]=1;
 for(let i=2;i<=M;i++){if(!spf[i]){spf[i]=i;ps.push(i);if(i*i<=M)for(let j=i*i;j<=M;j+=i)if(!spf[j])spf[j]=i}const p=spf[i],v=i/p;mu[i]=v%p?-mu[v]:0;lam[i]=-lam[v]}
 const C=(n,k)=>{if(k>n||k<0)return 0;let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return Math.round(r)};
 const fac=t=>{const f=[];while(t>1){f.push(spf[t]);t/=spf[t]}return f};
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 let conv=0,bonf=0,prefix=0,integers=0,witnesses=0,levels=0,projectors=0,kernel=0,aggregate=0,extremal=0;
 for(let t=1;t<=M;t++){let v=0;for(let a=1;a*a<=t;a++)if(t%(a*a)===0)v+=mu[t/(a*a)];assert(v===lam[t],"lambda convolution");conv++}
 const L=new Int32Array(4001);for(let t=1;t<=4000;t++)L[t]=L[t-1]+lam[t];
 for(const q of [2,3,5,7,11,13,19,31]){
  const small=ps.filter(p=>p<=q),terms=[{e:1,j:0}];
  for(const p of small){const nx=[];for(const a of terms)if(a.j<4&&a.e*p<=4000)nx.push({e:a.e*p,j:a.j+1});terms.push(...nx)}
  for(let t=1;t<=4000;t++){const r=small.filter(p=>t%p===0).length,I=+(r===0);for(const k of [2,4,6,8]){let P=0;for(let j=0;j<=k;j++)P+=(-1)**j*C(r,j);assert(P>=I&&P-C(r,k)<=I,"Bonferroni");bonf++}}
  for(let x=10;x<=4000;x+=37){let v=0,P=0,E=0;for(let t=1;t<=x;t++)if(t===1||spf[t]>q)v+=lam[t];for(const a of terms){P+=L[Math.floor(x/a.e)];if(a.j===4)E+=Math.floor(x/a.e)}assert(Math.abs(v-P)<=E,"signed truncation");prefix++}
 }
 function weight(p,q,u,v){let w=0;const d=BigInt(p*q),U=BigInt(u),V=BigInt(v),t=d*U*V;for(const k of [1n,2n,3n,5n,8n,13n]){const on=k<BigInt(p*p)&&k*(U>V?U:V)<d*(U<V?U:V);assert(on===(k<BigInt(p*p)&&k*U*U<t&&d*d*U*U>k*t),"level band");levels++;if(on)w++}return w}
 const summaries=[];
 for(const N of [30,45,60,90,120,180]){
  const lo=N*N,hi=4*N*N,byT=new Map(),shell=[0,0,0,0],windows=[0,0,0,0];let weightedEven=0,weightedAll=0;
  for(let t=lo+1;t<hi;t++){integers++;if(!mu[t])continue;const f=fac(t);if(f.length<4||f[1]>31)continue;const [p,q]=f,r=t/(p*q),a=[0,0,0,0];let sym=0;
   for(let u=1;u*u<=r;u++)if(r%u===0){const v=r/u;for(const [U,V] of u===v?[[u,v]]:[[u,v],[v,u]]){const w=weight(p,q,U,V);if(!w)continue;assert(gcd(U,V)===1&&spf[U]>q&&spf[V]>q,"rough blocks");witnesses++;assert((1+lam[U]*lam[V])/2===+(lam[t]===1),"even projector");projectors++;a[0]+=w;a[1]+=w*lam[U]*lam[V];a[2]+=w*lam[V];a[3]+=w*+(lam[t]===1);sym+=w*(lam[U]+lam[V])/2}}
   assert(a[2]===sym&&(a[0]+a[1])/2===a[3],"exchange and projector");aggregate++;if(a[0])byT.set(t,a)
  }
  for(const p of ps.filter(p=>p<=31))for(const q of ps.filter(q=>q>p&&q<=31)){const d=p*q;for(let u=Math.max(2,Math.floor(N/d));u<2*N;u++){if(spf[u]<=q||!mu[u])continue;for(let v=Math.max(2,Math.floor(lo/(d*u))+1);v<=Math.min(2*N-1,Math.floor((hi-1)/(d*u)));v++){if(spf[v]<=q||!mu[v]||gcd(u,v)!==1)continue;const w=weight(p,q,u,v);shell[0]+=w;shell[1]+=w*lam[u]*lam[v];shell[2]+=w*lam[v];shell[3]+=w*+(lam[u]===lam[v])}}}
  for(let n=N;n<2*N;n++){const H=2*n+1,h=BigInt(H),den=h**4n;for(let t=n*n+1;t<(n+1)**2;t++){const a=byT.get(t);if(!a)continue;for(let j=0;j<4;j++)windows[j]+=a[j];const i=BigInt(t-n*n),w=30n*i*i*(h-i)*(h-i),cap=135n*den,scaled=128n*w,def=cap>scaled?cap-scaled:0n;assert(scaled*BigInt(a[3])>=cap*BigInt(a[3])-def*BigInt(a[0]),"kernel comparison");kernel++;weightedEven+=Number(w)/Number(den)*a[3];weightedAll+=Number(w)/Number(den)*a[0]}}
  assert(shell.every((x,j)=>x===windows[j]),"shell vs windows");aggregate++;summaries.push({N,total:shell[0],even:shell[3],contrast:shell[1],signed:shell[2],weightedEven,weightedAll})
 }
 for(const h of [4,6,8,10,12,14]){const w=Array.from({length:h},(_,i)=>{const x=BigInt(2*i+1),H=BigInt(2*h);return 30n*x*x*(H-x)*(H-x)}),min=w.slice().sort((a,b)=>a<b?-1:a>b?1:0).slice(0,h/2).reduce((a,b)=>a+b,0n);for(let s=0;s<1<<h;s++){let k=0,v=0n;for(let i=0;i<h;i++)if(s>>i&1){k++;v+=w[i]}if(k===h/2){assert(v>=min,"half mass minimum");extremal++}}}
 assert(2n*(10n*16n-15n*4n+6n)*256n===53n*1024n,"integral constant");
 return {conv,bonf,prefix,integers,witnesses,levels,projectors,kernel,aggregate,extremal,summaries}
}
console.log(JSON.stringify(run(),null,2));
