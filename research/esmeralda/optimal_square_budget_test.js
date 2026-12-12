"use strict";
function run(){
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 const max=260000,spf=new Int32Array(max+1), primes=[];
 for(let i=2;i<=max;i++){if(!spf[i]){spf[i]=i;primes.push(i)}for(const p of primes){if(p>spf[i]||i*p>max)break;spf[i*p]=p}}
 const factor=t=>{let f=[];while(t>1){let p=spf[t],e=0;do{t/=p;e++}while(t>1&&spf[t]===p);f.push([p,e])}return f};
 const primorial=q=>{let v=1,k=0;while(v*primes[k]<=q){v*=primes[k++]}return [v,k]};
 const euler=q=>factor(q).reduce(([a,b],[p])=>[a*BigInt(p*p-1),b*BigInt(p*p)],[1n,1n]);
 let optimizerChecks=0,tailChecks=0,foldChecks=0,weightChecks=0,lowerChecks=0,windows=0;
 const small=primes.filter(p=>p<=31),den=small.reduce((a,p)=>a*BigInt(p*p),1n), units=small.map(p=>den/BigInt(p*p));
 for(let q=1;q<=5000;q++){let [v,k]=primorial(q),[a,b]=euler(q),[c,d]=euler(v);if(a*d<c*b)throw Error('Euler optimizer');optimizerChecks++;
 let fs=factor(q).map(x=>x[0]);if(fs.length>k)throw Error('cardinality');
 let left=small.reduce((s,p,i)=>s+(q%p?units[i]:0n),0n),right=units.slice(k).reduce((s,x)=>s+x,0n);if(left<right)throw Error('tail');tailChecks++;}
 for(let n=64;n<=500;n+=4){windows++;let X=n*n,B=(n+1)**2,H=B-X;
 const W=t=>30n*BigInt(t-X)**2n*BigInt(B-t)**2n;
 const lamWeight=p=>BigInt(p%13+1);
 let rows=[];
 for(let t=X+1;t<B;t++){const f=factor(t),odd=f.filter(x=>x[1]%2===1);let predicted=odd.length===1?BigInt((odd[0][1]+1)/2)*lamWeight(odd[0][0]):0n,prime=f.length===1?lamWeight(f[0][0]):0n,real=0n;
 for(let a=1;a*a<=t;a++){if(t%(a*a))continue;const m=t/(a*a);if(m>1&&factor(m).length===1)real+=lamWeight(spf[m]);}
 if(real!==predicted)throw Error('fold');foldChecks++;rows.push([t,(predicted-prime)*W(t)]);}
 let direct=new Map(),pMass=new Map();
 for(let a=2;a<=n;a++){let s=0n,ps=0n;for(let m=Math.floor(X/(a*a))+1;a*a*m<B;m++){if(m<=1)continue;let f=factor(m);if(f.length===1){let v=W(a*a*m)*lamWeight(f[0][0]);s+=v;if(f[0][1]===1)ps+=v;}}direct.set(a,s);pMass.set(a,ps);}
 for(const Q of [1,2,6,30,210,primorial(n)[0]]){let x=rows.reduce((s,[t,v])=>s+(gcd(t,Q)===1?v:0n),0n),y=0n;
 for(let a=2;a<=n;a++)if(gcd(a,Q)===1){for(let m=Math.floor(X/(a*a))+1;a*a*m<B;m++)if(m>1&&gcd(m,Q)===1&&factor(m).length===1)y+=W(a*a*m)*lamWeight(spf[m]);}
 if(x!==y)throw Error('R');weightChecks++;
 // Positive lower envelope: all selected a=prime, with cofactors coprime to Q explicitly checked.
 let low=0n;for(const a of small)if(gcd(a,Q)===1){for(let m=Math.floor(X/(a*a))+1;a*a*m<B;m++)if(m>1&&gcd(m,Q)===1&&spf[m]===m)low+=W(a*a*m)*lamWeight(m);}
 if(low>x)throw Error('positive lower');lowerChecks++;
 }
 }
 return {optimizerChecks,tailChecks,foldChecks,weightChecks,lowerChecks,windows};
}
console.log(JSON.stringify(run()));
