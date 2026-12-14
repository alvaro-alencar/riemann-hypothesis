function run(){
 const limit=1500000,spf=new Int32Array(limit+1);
 for(let i=2;i<=limit;i++)if(!spf[i])for(let j=i;j<=limit;j+=i)if(!spf[j])spf[j]=i;
 function fac(t){let f=[];while(t>1){let p=spf[t],e=0;while(t%p===0){t/=p;e++}f.push([p,e])}return f}
 function divs(f){let d=[[1,1]];for(const [p,e] of f){let a=[];for(const [v,s] of d)for(let k=0;k<=e;k++)a.push([v*p**k,s*(-1)**k]);d=a}return d}
 const assert=(c,m)=>{if(!c)throw Error(m)};
 let count=0,pBelow=0,pAbove=0,checks=0,nonzero=0,retainedPositive=0;
 for(let t=2;t<=limit;t++){
  const f=fac(t),odd=f.filter(([p,e])=>e===1).map(([p])=>p),sq=f.filter(([p,e])=>e===2).map(([p])=>p);
  if(sq.length!==1||odd.length<4||odd.length%2||f.length!==odd.length+1)continue;
  const r=sq[0],[p,q]=odd,b=t/(r*r);count++;if(p<r)pBelow++;else pAbove++;
  let N=1n,D=1n,M=1n,E=1n;
  for(const [d,s] of divs(f))if(d*d<t){let x=BigInt(t),y=BigInt(d)**2n;if(s===1){N*=x;D*=y}else{N*=y;D*=x}}
  for(const [U1,s] of divs(odd.slice(2).map(p=>[p,1]))){
   const V1=b/(p*q*U1);
   for(let j=0;j<3;j++){
    const U=U1*r**j,V=V1*r**(2-j);
    assert(p*q*U*V===t,"split");
    let h=BigInt(p*q*Math.min(U,V)),k=BigInt(Math.max(U,V));
    if(h<k)h=k;if(h>BigInt(p*p)*k)h=BigInt(p*p)*k;
    if(h>k)nonzero++;
    if(s*(-1)**j===1){M*=h;E*=k}else{M*=k;E*=h}checks++;
   }
  }
  assert(N*E===D*M,"coefficient "+t);
  if(p>r&&N>D)retainedPositive++;
 }
 const primes=[];for(let p=2;p<=limit;p++)if(spf[p]===p)primes.push(p);
 const rows=[];
 for(const z of [10,30,100,300,1000,3000]){
  let rTail=0,qTail=0,S=0,T=0;
  for(let i=primes.length-1;i>=0&&primes[i]>z;i--){
   const p=primes[i],l=Math.log(p);S+=l/p*qTail*rTail;T+=1/p*rTail;rTail+=1/(p*p);qTail+=1/(p*l);
  }
  rows.push({z,S,scaled:S*z*Math.log(z)**2,T,scaledT:T*z*Math.log(z)**2});
 }
 return {count,pBelow,pAbove,checks,nonzero,retainedPositive,rows};
}
console.log(JSON.stringify(run()));
