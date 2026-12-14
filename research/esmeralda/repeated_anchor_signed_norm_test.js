function run(){
 const limit=300000,spf=new Int32Array(limit+1),lam=new Int8Array(limit+1);lam[1]=1;
 for(let i=2;i<=limit;i++){if(!spf[i]){spf[i]=i;for(let j=i*i;j<=limit;j+=i)if(!spf[j])spf[j]=i;}lam[i]=-lam[i/spf[i]];}
 function split(t){let a=1,b=1,odd=[],f=[];while(t>1){let p=spf[t],e=0;while(t%p===0){t/=p;e++;}a*=p**Math.floor(e/2);if(e%2){b*=p;odd.push(p);}f.push([p,e]);}return {a,b,odd,f};}
 function divs(f){let d=[1];for(const [p,e] of f){let old=d.slice();for(let j=1;j<=e;j++)for(const x of old)d.push(x*p**j);}return d;}
 function evenVal(d,p){let e=0;while(d%p===0){d/=p;e++;}return !(e%2);}
 function gcd(a,b){while(b){let r=a%b;a=b;b=r;}return a;}
 function add(R,num,den,s){if(s===1){R[0]*=num;R[1]*=den;}else{R[0]*=den;R[1]*=num;}}
 function check(x,msg){if(!x)throw Error(msg);}
 let cases=0,even=0,odd=0,quartets=0,overlap=0,rough=0;
 for(let t=2;t<=limit;t++){let B=split(t);if(B.a<2||B.odd.length<2)continue;let p=B.odd[0],q=B.odd[1],n=Math.floor(Math.sqrt(t));let P=[1n,1n],K=[1n,1n];cases++;if(gcd(B.a,B.b)>1)overlap++;if(t%2&&t%3&&t%5)rough++;
 for(const d of divs(B.f)){
 if(d<=n)add(P,BigInt(t),BigInt(d)*BigInt(d),lam[d]);
 if(!evenVal(d,p)||!evenVal(d,q))continue;
 let U=d,V=t/(p*q*U);check(Number.isInteger(V),"V "+t);
 let s=split(U),v=split(V),g=gcd(s.b,v.b),U1=s.b/g,V1=v.b/g;
 check(g*s.a*v.a===B.a&&U1*V1*p*q===B.b&&gcd(g,B.b)===1,"bijection "+t);
 let num=BigInt(p*q)*BigInt(Math.min(U,V)),den=BigInt(Math.max(U,V));
 if(num<den)num=den; if(num>BigInt(p*p)*den)num=BigInt(p*p)*den;
 add(K,num,den,lam[V]);quartets++;
 }
 if(B.odd.length%2===0){even++;check(K[0]*P[1]===K[1]*P[0],"even "+t);}
 else{odd++;check(K[0]===K[1],"odd "+t);}
 }
 return {limit,cases,even,odd,quartets,overlap,rough};
}
console.log(JSON.stringify(run()));
