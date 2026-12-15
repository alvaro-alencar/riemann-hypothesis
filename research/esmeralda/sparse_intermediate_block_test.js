// Etapa 149: exact centered coefficient with moving intermediate block and tilted Euler product.
const run=()=>{
 const check=(v)=>{if(!v)throw Error("assertion")};
 const N=200000,spf=new Int32Array(N+1);
 for(let p=2;p<=N;p++)if(!spf[p])for(let j=p;j<=N;j+=p)if(!spf[j])spf[j]=p;
 const divs=ps=>{let a=[[1n,1]];for(const p of ps)a=a.concat(a.map(([d,s])=>[d*BigInt(p),-s]));return a};
 let cases=0,terms=0,nonGap=0,tiltChecks=0;
 for(let t=2;t<=N;t++){
 let x=t,ps=[];while(x>1){let p=spf[x];ps.push(p);x/=p;if(x%p===0)break}if(x!==1||ps.length<4||ps.length%2)continue;
 let T=BigInt(t),an=1n,ad=1n;
 for(const [h,s] of divs(ps))if(h*h<T){if(s===1){an*=T;ad*=h*h}else{an*=h*h;ad*=T}}
 let p=BigInt(ps[0]),q=BigInt(ps[1]);
 for(let k=2;k<=ps.length;k++){
 let m=ps.slice(2,k),tail=ps.slice(k),M=m.reduce((a,b)=>a*BigInt(b),1n),R=tail.reduce((a,b)=>a*BigInt(b),1n);
 let bn=1n,bd=1n;
 for(const [c,sc] of divs(m))for(const [u,su] of divs(tail)){
 let a=c*c*u*u,b=M*R;if(a<b)[a,b]=[b,a];
 let num=p*q*b,den=a;if(num<=den)continue;if(num>p*p*den){num=p*p*den}
 if(sc*su===1){bn*=num;bd*=den}else{bn*=den;bd*=num}terms++;
 }
 check(an*bd===ad*bn);cases++;if(k>2&&tail.length>0)nonGap++;
 }
 }
 const primes=[3,5,7,11,13,17,19,23,29,31,37,41];
 for(let j=1;j<=primes.length;j++){
 let pp=primes.slice(0,j),D=pp.reduce((a,p)=>a*BigInt(p),1n);
 for(let M=0;M<=j;M++){
 let lhs=0n,rhs=1n;
 for(let mask=0;mask<2**j;mask++){let d=1n,k=0;for(let i=0;i<j;i++)if(mask>>i&1){d*=BigInt(pp[i]);k++}if(k<=M)lhs+=(D/d)*(2n**BigInt(k))}
 for(const p of pp)rhs*=BigInt(p+1);
 check(lhs<=(2n**BigInt(M))*rhs);tiltChecks++;
 }
 }
 return {limit:N,cases,nonGap,terms,tiltChecks};
};
console.log(JSON.stringify(run()));
