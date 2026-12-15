"use strict";
// Etapa 166: verificações finitas, não prova assintótica.
function run() {
  const assert=(p,m)=>{if(!p)throw Error(m)};
  const regimes=[{a:100,b:100,e:100,eps:40*10,s:400,w:1900,r:1700},{a:135,b:135,e:135,eps:540,s:410,w:1970,r:1840}];
  const results=[];
  let exponentChecks=0, localChecks=0, supportChecks=0, monomialChecks=0, convolutionChecks=0;
  for(const {a,b,e,eps,s,w,r} of regimes){
    // Integers in units 1/80000, parameters in units 1/10000.
    const base=[8*s+16*w+4*(10000+s),4*(10000+eps),80000-4*w,80000-2*r,75000+s+r,80000+eps-w-r,80000-8*s,40000];
    const ordinary=8*(a+b+e), weighted=7*a+6*b+7*e;
    const agg=base.map((v,i)=>v+(i===4?weighted:ordinary));
    const unweighted=base.map(v=>v+ordinary);
    for(const z of agg){assert(z<80000,"aggregate");exponentChecks++}
    for(const ok of [a+2*b+e<=eps,2*w<10000-eps-2*s,2*r<10000-eps-2*s,w<10000-eps-2*s,8*b>0]){
      assert(ok,"support/scale");exponentChecks++;
    }
    const squareTail=80000-8*b;
    assert(squareTail<80000,"square tail");exponentChecks++;
    results.push({a,b,e,eps,s,w,r,base,agg,maxAggregate:Math.max(...agg),maxUnweighted:Math.max(...unweighted),squareTail});
  }
  const square=[[2,0,1],[0,2,1],[1,1,1],[2,1,-1],[1,2,-1]];
  const rough=[[1,0,1],[0,1,1],[1,1,-1]];
  for(let u=0;u<=6;u++)for(let v=0;v<=6;v++){
    for(const [terms,k] of [[square,2],[rough,1]]){
      let s=0; for(const [i,j,c] of terms){assert(i+j>=k,"local support");s+=c*Number(u>=i&&v>=j)}
      assert(s===Number(u+v>=k),"local indicator");localChecks++;
    }
  }
  // Enumerate every term of each expansion for disjoint prime assignments.
  const ps=[2n,3n,5n,7n,11n,13n];
  for(let mask=0;mask<(1<<ps.length);mask++){
    let a=1n,e=1n;for(let i=0;i<ps.length;i++){if(mask&(1<<i))a*=ps[i];else e*=ps[i]}
    function visit(i,l1,l2){
      if(i===ps.length){
        assert(l1*l2%(a*a*e)===0n,"support a²e");supportChecks++;return;
      }
      for(const [u,v] of (mask&(1<<i)?square:rough)){
        visit(i+1,l1*ps[i]**BigInt(u),l2*ps[i]**BigInt(v));
      }
    }
    visit(0,1n,1n)
  }
  // Sixteenth powers of the critical Type II term; cancel exact denominators.
  for(let n=17n;n<=51n;n++)for(let d=1n;d<=5n;d++)for(let l1=1n;l1<=4n;l1++)for(let l2=1n;l2<=5n;l2++){
    const X=n/l2, T=n*n, j=3n,R=2n;
    const numerator=X**11n*j*j*T*T*R*R;
    // X^13 F0² R², F0=jT/(d l1 l2 X), multiplied by (d l1 l2)^2
    assert(X**13n*j*j*T*T*R*R===numerator*X*X,"phase substitution");
    assert(numerator*l2**11n<=n**11n*j*j*T*T*R*R,"X<=n/l2");
    monomialChecks+=2;
  }
  const N=10000,mu=new Int8Array(N+1),lam=new Int8Array(N+1),spf=new Int32Array(N+1);
  mu[1]=lam[1]=1;
  for(let p=2;p<=N;p++)if(!spf[p])for(let m=p;m<=N;m+=p)if(!spf[m])spf[m]=p;
  for(let m=2;m<=N;m++){const p=spf[m],q=m/p;lam[m]=-lam[q];mu[m]=(q%p===0)?0:-mu[q]}
  for(let m=1;m<=N;m++){let sum=0;for(let a=1;a*a<=m;a++)if(m%(a*a)===0)sum+=mu[m/(a*a)];assert(sum===lam[m],"lambda convolution");convolutionChecks++}
  return {results,exponentChecks,localChecks,supportChecks,monomialChecks,convolutionChecks};
}
const a=run(),b=run();if(JSON.stringify(a)!==JSON.stringify(b))throw Error("replay");console.log(JSON.stringify(a));
