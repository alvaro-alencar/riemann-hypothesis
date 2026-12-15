// Esmeralda 148: exact rational exponent identities and divisor witness.
function run(){
 const limit=300000,spf=new Int32Array(limit+1);
 for(let p=2;p<=limit;p++)if(!spf[p])for(let j=p;j<=limit;j+=p)if(!spf[j])spf[j]=p;
 function check(ok){if(!ok)throw Error("assertion");}
 function factors(t){let f=[];while(t>1){let p=spf[t];t/=p;if(t%p===0)return null;f.push(p);}return f;}
 function divisors(f){let out=[[1n,1]];for(let p of f)out=out.concat(out.map(([a,s])=>[a*BigInt(p),-s]));return out;}
 function mul(r,a,b,s){if(s===1){r[0]*=a;r[1]*=b;}else{r[0]*=b;r[1]*=a;}}
 function equal(r,s){return r[0]*s[1]===r[1]*s[0];}
 let cases=0, multi=0, maxAnchors=0, bands=0, terms=0, tails=0, positive=0;
 for(let t=2;t<=limit;t++){
  let f=factors(t);if(!f||f.length<4||f.length%2)continue;
  let T=BigInt(t),direct=[1n,1n];
  for(let [h,s] of divisors(f))if(h*h<T)mul(direct,T,h*h,s);
  for(let k=2;k<=f.length;k++){
   let p=BigInt(f[0]),q=BigInt(f[1]),m=f.slice(2,k),rest=f.slice(k);
   let M=m.reduce((a,b)=>a*BigInt(b),1n),d=p*q*M,group=[1n,1n];
   for(let [c,sc] of divisors(m))for(let [U,su] of divisors(rest)){
    let V=T/(d*U),a=c*c*U,b=M*V;if(a>b)[a,b]=[b,a];
    let num=p*q*a,den=b;
    if(num<den){num=1n;den=1n;}else if(num>p*p*den){num=p*p;den=1n;}
    mul(group,num,den,sc*su);terms++;
    for(let S of [1n,p,p*p]){
      let lhs=num>S*den;
      let rhs=S<p*p && T*S<(p*q*c*U)**2n && S*(c*U)**2n<T;
      check(lhs===rhs);bands++;
    }
   }
   check(equal(direct,group));cases++;if(k>=3)multi++;maxAnchors=Math.max(maxAnchors,k);
   if(group[0]>group[1])positive++;
   // Test divisor witness for d>B, with Z largest small prime.
   let Z=BigInt(f[k-1]);
   for(let B of [Z,Z*Z,100n]){
    if(d<=B)continue;
    let e=1n;for(let prime of f.slice(0,k)){if(e*Z>B)break;e*=BigInt(prime);}
    check(e*Z>B&&e<=B&&d%e===0n);tails++;
   }
  }
 }
 return {limit,cases,multi,maxAnchors,terms,bands,tails,positive};
}
console.log(JSON.stringify(run()));
