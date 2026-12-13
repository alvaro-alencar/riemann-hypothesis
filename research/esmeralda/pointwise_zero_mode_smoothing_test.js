'use strict';
function run(){
 const Nmax=12000, P=new Int32Array(Nmax+1), lam=new Int8Array(Nmax+1); lam[1]=1;
 for(let i=2;i<=Nmax;i++){if(!P[i])for(let j=i;j<=Nmax;j+=i)if(!P[j])P[j]=i;lam[i]=-lam[i/P[i]];}
 let rows=0, bands=0, checks=0, transpose=0, bonf=0, empty=0, actual=0, synthetic=0;
 const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
 for(const N of [180,300,600,1200,2400,4800])for(const [p,q] of [[2,3],[2,5],[3,5],[3,7],[5,11]])for(const M of [3,9,27,61])for(const j of [N,N+Math.floor(N/3),2*N-M]){
 if(j<N||j+M>2*N)continue;
 const d=p*q, lo=Math.max(1,Math.floor(N/d)), hi=2*N, h=Math.max(1,Math.floor(M/(2*d))), A=j*j, B=(j+M)**2;
 const rough=v=>v===1||P[v]>q;
 for(const mode of [0,1,2]) {
 const f=v=>mode===2?((v*37+Math.floor(v/7))%3)-1:(rough(v)?lam[v]:0);
 const a=u=>mode===2?((u*17+Math.floor(u/3))%3)-1:(rough(u)?(mode===0?lam[u]:1):0);
 const G=new Int32Array(hi+1);
 for(let v=lo;v<=hi;v++)for(let k=1;k<=h;k++)G[v]+=f(v+k);
 for(const ell of [1,2,p,p*p]){
 if(ell>=p*p)continue;
 rows++;if(mode===2)synthetic++;else actual++;
 let raw=0, sm=0, sumabsA=0, boundary=0;const C=new Int32Array(hi+1), absC=new Int32Array(hi+1);
 for(let u=lo;u<=hi;u++){
 const au=a(u);if(!au)continue;sumabsA+=Math.abs(au);
 // tau(log(u/v)) > log(ell), both inequalities strict.
 const left=Math.max(lo,Math.floor(A/(d*u))+1,Math.floor(ell*u/d)+1);
 const right=Math.min(hi,Math.ceil(B/(d*u))-1,Math.ceil(d*u/ell)-1);
 if(right<left){empty++;continue;}bands++;
 let r=0,s=0;
 for(let v=left;v<=right;v++){r+=f(v);s+=G[v];C[v]+=au;absC[v]+=Math.abs(au);}
 assert(Math.abs(h*r-s)<=h*(h+1),"row smoothing");checks++;
 raw+=au*r;sm+=au*s;boundary+=Math.abs(au)*Math.abs(h*r-s);
 }
 assert(Math.abs(h*raw-sm)<=boundary&&boundary<=h*(h+1)*sumabsA,"global smoothing");
 let trans=0,env=0;
 for(let v=lo;v<=hi;v++){
 trans+=G[v]*C[v];env+=Math.abs(G[v])*absC[v];
 assert(Math.abs(C[v])<=absC[v]&&absC[v]<=Math.floor((B-1)/(d*v))-Math.floor(A/(d*v)),"column envelope");transpose++;
 }
 assert(trans===sm&&Math.abs(sm)<=env,"transpose");checks+=2;
 }
 }
 }
 for(const qs of [3,5,7,11,13]) {
 const primes=[];for(let x=2;x<=qs;x++)if(P[x]===x)primes.push(x);
 for(let l=0;l<100;l+=3)for(let len=1;len<=90;len+=7){
 let count=0;for(let x=l+1;x<=l+len;x++)if(x===1||P[x]>qs)count++;
 for(let k=0;k<=primes.length;k++){
 let poly=0;for(let mask=0;mask<(1<<primes.length);mask++){
 let num=0,d=1;for(let i=0;i<primes.length;i++)if(mask>>i&1){num++;d*=primes[i];}
 if(num<=k)poly+=(num%2?-1:1)*(Math.floor((l+len)/d)-Math.floor(l/d));
 }
 assert(k%2?poly<=count:poly>=count,"Bonferroni");bonf++;
 }
 }
 }
 return {rows,bands,checks,transpose,bonf,empty,actual,synthetic};
}
console.log(JSON.stringify(run()));
