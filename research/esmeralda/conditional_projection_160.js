// Esmeralda: certified deterministic finite-volume lower bounds.
// Node.js (no dependencies). All certificates use BigInt; decimals are display only.
function run(B=8,M=256,K=5,A=64) {
  const S=1n<<48n,Q=1n<<80n, bb=BigInt(B), mm=BigInt(M), aa=BigInt(A);
  const abs=x=>x<0n?-x:x;
  const div=(a,b)=>a/b; // truncation toward zero, error < 1 unit
  const check=(x,msg)=>{if(!x)throw Error(msg)};
  const print=(a,b)=>Number(a)/Number(b);
  // f0: average over midpoints a=(2l+1)/(2A), CDF at x=i/M.
  let f0=[];
  for(let i=0;i<=2*M;i++){
    let sum=0n; const x=BigInt(i);
    for(let l=0;l<A;l++){
      const p=BigInt(2*l+1), d=2n*aa*mm;
      const v=d+p*mm-2n*aa*x;
      if(v<=0n)sum+=S;
      else if(2n*aa*x<=d-p*mm)sum+=S*(mm+x)/(2n*mm);
      else sum+=S-S*v*v*(2n*aa)/(8n*p*d*d);
    }
    f0.push(sum/aa);
  }
  check(f0[0]===S/2n&&f0[2*M]===S,'initial endpoints');
  // At x>=0, cumulative F is represented on grid, piecewise affine.
  // Integral 0..h of 2r F(i/r) dr, h=H/B. Input grid indices.
  function prepare(N){
    const n=BigInt(N), n2=n*n, b2=bb*bb;
    const w0=[],w1=[];
    for(let j=1;j<N;j++){
      const z=BigInt(j);w0[j]=Q/(z*z*(z+1n));w1[j]=Q/(z*(z+1n)*(z+1n));
    }
    const rows=[null];
    for(let H=1;H<=B;H++){
      const h=BigInt(H), h2=Q*h*h/b2, a=[];
      for(let i=1;i<N;i++){
        const z=BigInt(i), z2=z*z;
        if(z*bb>=n*h){a[i]=null;continue;}
        const j=Number(z*bb/h), jj=BigInt(j), jp=jj+1n;
        const delta=h*jp-z*bb;
        const den=b2*jp*jp;
        const p0=jp*delta*delta;
        const p1=h*h*jp*jp-z2*b2-p0;
        check(j>=1&&j<N&&p0>=0n&&p1>=0n,'partial weights');
        a[i]=[j,z2,Q*p0/den,Q*p1/den,Q*z2/n2];
      }
      rows[H]={h2,a};
    }
    return {w0,w1,rows,N};
  }
  const pre=Array.from({length:K},(_,k)=>prepare((k+2)*M));
  function children(f,k,visit){
    const {w0,w1,rows,N}=pre[k], total=k===0?S:0n, parity=k%2===0?1n:-1n;
    const tail=Array(N+1).fill(0n);
    for(let j=N-1;j>=1;j--)tail[j]=tail[j+1]+w0[j]*f[j]+w1[j]*f[j+1];
    let prev=Array(N+1).fill(0n),prevConst=0n;
    for(let H=1;H<=B;H++){
      const {h2,a}=rows[H], cons=h2*total, arr=Array(N+1);arr[0]=h2*f[0];arr[N]=cons;
      for(let i=1;i<N;i++){
        const row=a[i];
        if(row===null)arr[i]=cons;
        else {const [j,z2,p0,p1,pt]=row;arr[i]=z2*tail[j+1]+p0*f[j]+p1*f[j+1]+pt*total;}
      }
      const p=BigInt(2*H-1), dc=cons-prevConst, d=arr.map((x,i)=>x-prev[i]);
      const get=i=>i<0?dc-parity*d[Math.min(-i,N)]:d[Math.min(i,N)];
      const g=Array(N+M+1);
      for(let i=0;i<N+M;i++)g[i]=div((get(i-M)-get(i+M))*bb*bb,2n*p*Q);
      g[N+M]=0n;
      check((k%2===0||g[0]===0n),'parity endpoint');
      visit(g,p); prev=arr;prevConst=cons;
    }
  }
  const norms=Array(K+1).fill(0n), tvs=Array(K+1).fill(0n), counts=Array(K+1).fill(0);
  function walk(f,k,weight){
    const parity=k%2===0?1n:-1n;
    for(const v of f)check(abs(v)<=2n*S,'CDF bound');
    let norm=0n,tv=0n,old=0n;
    for(let i=0;i<f.length-1;i++){
      const m=f[i+1]-f[i];norm+=abs(m);
      tv+=i===0?(1n-parity)*abs(m):2n*abs(m-old); old=m;
    }
    tv+=2n*abs(old); // TV of density = M*tv/S
    norms[k]+=2n*norm*weight;tvs[k]+=tv*weight;counts[k]++;
    if(k<K)children(f,k,(g,p)=>walk(g,k+1,weight*p));
  }
  walk(f0,0,1n);
  // Certify lower bounds with outward rounding in units 1/S.
  // Initial midpoint coupling 1/(8A); projection h/2; CDF rounding <=2/S at nodes.
  // Initial L1 rounding <=4*N*2/S, N=2M.
  const ceil=(x,y)=>(x+y-1n)/y;
  let error=ceil(S,8n*aa)+ceil(S,2n*mm)+16n*mm;
  const out=[];let totalLower=0n;
  for(let k=0;k<=K;k++){
    const den=(bb*bb)**BigInt(k), lo=norms[k]/den-error;
    // For k<=2 previous exact bounds are stronger; this also tests the new procedure.
    totalLower+=lo>0n?lo:0n;
    out.push({k,paths:counts[k],approx:print(norms[k],den*S),error:print(error,S),lower:print(lo,S),lowerUnits:String(lo),avgTV:print(tvs[k]*mm,den*S)});
    if(k<K){
      const N=BigInt((k+2)*M), Nnew=N+mm;
      // Weighted projection loss: (h/2)E(1/r)*TV = h*TV; avg tvs/S.
      const proj=ceil(tvs[k],den);
      // Each integral A_H error <= 2(2N^3+4)/Q for |F|<=2;
      // four integral evaluations, factor 1/(2P), P>=1/B^2; truncation 1/S.
      const eps=ceil(4n*bb*bb*(2n*N*N*N+4n)*S,Q)+1n;
      // L1 error of CDF interpolation at most 4*Nnew*eps/S.
      error+=proj+4n*Nnew*eps;
    }
  }
  // Exact check against previously certified m0,m1,m2 upper bounds, plus new target bounds.
  for(let k=0;k<=Math.min(2,K);k++){
    const ub=[1000000000n,963766484n,962012689n][k]; 
    check(BigInt(out[k].lowerUnits)*1000000000n<=ub*S,'known upper bound');
  }
  if(B===8&&M===256&&K===5&&A===64){
    for(const [k,num] of [[3,85],[4,70],[5,50]])check(BigInt(out[k].lowerUnits)*100n>BigInt(num)*S,'new lower bound '+k);
  }
  return {B,M,K,A,scale:String(S),out,totalLower:print(totalLower,S)};
}
if(typeof process!=='undefined')console.log(JSON.stringify(run(...process.argv.slice(2).map(Number)),null,2));
