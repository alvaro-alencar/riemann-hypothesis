function run(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 function powmod(a,e,n){let r=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r}
 function prime(n){if(n<2n)return false;for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(n===p)return true;if(n%p===0n)return false}assert(n<2n**64n,"MR range");let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++}for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){a%=n;if(!a)continue;let x=powmod(a,d,n);if(x===1n||x===n-1n)continue;let ok=false;for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n){ok=true;break}}if(!ok)return false}return true}
 function next(n){while(!prime(n))n++;return n}
 function ratioA(fs){let t=1n;for(const [p,e] of fs)t*=p**BigInt(e);let num=1n,den=1n;
 function rec(i,d,par){if(i===fs.length){if(d*d<t){if(!par){num*=t;den*=d*d}else{num*=d*d;den*=t}}return}const [p,e]=fs[i];for(let k=0;k<=e;k++)rec(i+1,d*p**BigInt(k),(par+k)%2)}
 rec(0,1n,0);return [num,den]}
 let rows=[], total=0, activeChecks=0, minDelta=Infinity;
 for(const Z of [1024n,4096n]){
  const ps=[];for(let p=2n*Z;p<=3n*Z;p++)if(prime(p))ps.push(p);
  let m=ps.length;let count=0;
  for(let i=0;i<64;i++){
   const r=ps[i%m],s=ps[(i+Math.floor(m/3))%m],w=ps[(i+Math.floor(2*m/3))%m], a=r*s*w;
   assert(r!==s&&r!==w&&s!==w,"distinct");
   const p=next(a/Z+1n), k=Z*Z*BigInt(Math.sqrt(Number(Z))),q=next(p*k);
   assert(p>3n*Z&&q>p&&p*q>=a*a,"domain");
   assert(q**10n>p**10n*Z**23n && q**5n<p**5n*Z**13n,"ratio band");
   let active=0;
   for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let l=-1;l<=1;l++){
    const es=[i,j,l],rs=[r,s,w];let num=1n,den=1n;
    for(let h=0;h<3;h++){if(es[h]>0)num*=rs[h]**2n;if(es[h]<0)den*=rs[h]**2n}
    const hi=num>den?num:den,lo=num>den?den:num;
    const actual=hi*p>lo*q, nonzero=es.filter(x=>x!==0), expected=nonzero.length>=2&&nonzero.every(x=>x===nonzero[0]);
    assert(actual===expected,"active hinge");activeChecks++;if(actual)active++;
   }
   assert(active===8,"eight active");
   const [num,den]=ratioA([[r,2],[s,2],[w,2],[p,1],[q,1]]);
   assert(num*q**4n===den*p*p*(a*p)**4n,"exact ratio");
   assert((a*p)**4n>q**4n*Z,"positive lower");
   minDelta=Math.min(minDelta,4*Math.log(Number(a*p)/Number(q))/Math.log(Number(Z)));
   total++;count++;
  }
  rows.push({Z:Number(Z),primes:m,cases:count});
 }
 return {total,activeChecks,minDeltaOverLogZ:minDelta,rows};
}
console.log(JSON.stringify(run(),null,2));
