function run(){
 const assert=(x,s)=>{if(!x)throw Error(s)};
 const M=1024*1024+2,sp=new Uint32Array(M+1);
 for(let p=2;p<=M;p++)if(!sp[p])for(let j=p;j<=M;j+=p)if(!sp[j])sp[j]=p;
 const primes=[];for(let p=2;p<=M;p++)if(sp[p]===p)primes.push(p);
 const power=new Uint32Array(M+1);
 for(const p of primes)for(let t=p;t<=M;){power[t]=p;if(t>M/p)break;t*=p}
 const abs=x=>x<0n?-x:x;
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 const lcm=(a,b)=>a/gcd(a,b)*b;
 let folds=0,powerChecks=0,semiChecks=0,capChecks=0,tailChecks=0,physicalChecks=0;
 const rows=[];
 const weights=(n,t)=>{let v=BigInt(t-n*n),H=BigInt(2*n+1);return v>0n&&v<H?30n*v*v*(H-v)*(H-v):0n};
 for(const N of [16,32,64,128,256,512]){
  let P=Math.floor(N**.9),max=0,ss=0;
  for(let n=N;n<2*N;n++){
   let X=n*n,Y=(n+1)**2,H=2*n+1,folded=0n,independent=0n,actual=0;
   for(let d=1;d<=P;d++){
    let b=0n,p=0n,r=0n,count=0;
    for(let m=Math.floor(X/d)+1;m*d<Y;m++)if(power[m]){
     let val=weights(n,d*m)*BigInt(power[m]);
     b+=val;
     if(sp[m]===m){p+=val;if(sp[d]===d){folded+=weights(n,d*m)*BigInt(d);actual+=2*Math.log(d)*Number(weights(n,d*m))/H**4/H}}
     else{r+=val;count++}
    }
    assert(b===p+r,"fold power split");folds++;
    for(let e=2;2**e<=Y/d;e++){
      let hits=0;
      for(let a=Math.max(2,Math.floor((X/d)**(1/e))-1);a**e<=Y/d+1;a++)if(X<d*a**e&&d*a**e<Y)hits++;
      assert(hits<=1,"at most one proper power base per exponent");powerChecks++;
    }
   }
   for(let t=X+1;t<Y;t++){let p=sp[t],q=t/p;if(p<=P&&q>p&&sp[q]===q)independent+=weights(n,t)*BigInt(p)}
   assert(independent===folded,"semiprime fold");semiChecks++;
   let main=0;for(const p of primes){if(p>P)break;main+=2*Math.log(p)/(p*Math.log(X/p))}
   const err=actual-main;ss+=err*err;max=Math.max(max,Math.abs(err));
  }
  rows.push({N,P,meanSquaredError:ss/N,maxError:max});
 }
 const ps=[2,3,5,7,11,13,17,19,23,29,31,37],D=ps.reduce((d,p)=>lcm(d,BigInt(p*p)),1n);
 for(let k0=1;k0<=4;k0++)for(let k=k0;k<=5;k++)for(let J=k+1;J<=ps.length;J++){
   let z=ps[k0-1],cap=ps.slice(0,J).map(p=>D/BigInt(Math.max(p,z)**2)),raw=ps.slice(0,J).map(p=>D/BigInt(p*p));
   let target=raw.slice(k).reduce((a,b)=>a+b,0n);
   for(let seed=0;seed<5;seed++){
    const xs=raw.map((_,i)=>BigInt((seed*11+i*7)%23)), err=xs.map((x,i)=>cap[i]*abs(x-10n));
    let totalErr=err.reduce((a,b)=>a+b,0n);
    for(let mask=0;mask<1<<J;mask++){
      let bits=0;for(let x=mask;x;x&=x-1)bits++;if(bits>k)continue;
      let mass=0n;
      for(let i=0;i<J;i++)if(!(mask>>i&1))mass+=raw[i]*xs[i];
      assert(mass>=10n*target-totalErr,"uniform adaptive lower cap");capChecks++;
    }
   }
 }
 for(let z of [5,11,19,31,53,97]){
   let B=3,A=z*B,T=10000;
   const pTail=primes.filter(p=>p>z&&p<=T);
   let s=0,composite=0,tail=0,primeTail=0;
   for(let a=z+1;a<=T;a++)if(sp[a]>z){s+=1/a**2;if(a>A)tail+=1/a**2;if(sp[a]===a&&a>A)primeTail+=1/a**2;else if(sp[a]!==a)composite+=1/a**2}
   let U=pTail.reduce((v,p)=>v+1/p**2,0);
   assert(composite<=U*U/(1-U)+1e-14,"rough composite geometric bound");
   assert(tail<=primeTail+composite+1e-14,"tail split");tailChecks+=2;
 }
 for(let n of [64,128,256,512]){
  const X=n*n,Y=(n+1)**2,z=5,A=15;
  let all=0n,small=0n,tail=0n;
  for(let a=2;a<=n;a++)if(sp[a]>z){
    for(let m=Math.floor(X/(a*a))+1;a*a*m<Y;m++)if(power[m]&&sp[m]>z){
      let w=weights(n,a*a*m)*BigInt(power[m]);all+=w;if(a<=A)small+=w;else tail+=w;
    }
  }
  assert(all===small+tail,"physical rough tail");physicalChecks++;
 }
 return {folds,powerChecks,semiChecks,capChecks,tailChecks,physicalChecks,rows};
}
console.log(JSON.stringify(run(),null,2));
