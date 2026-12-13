function run(){
 const assert=(v,s)=>{if(!v)throw Error(s)};
 const C=(n,k)=>{let c=1n;if(k<0||k>n)return 0n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c};
 const abs=x=>x<0n?-x:x;
 const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 const rat=(n,d=1n)=>{if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]};
 const mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
 const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
 const cmp=(a,b)=>{let d=a[0]*b[1]-b[0]*a[1];return d<0n?-1:d>0n?1:0};
 const power=(a,k)=>rat(a[0]**BigInt(k),a[1]**BigInt(k));
 const factorial=k=>{let f=1n;for(let i=2;i<=k;i++)f*=BigInt(i);return f};
 const pop=x=>{let k=0;while(x){x&=x-1;k++}return k};
 const choose=(a,k)=>{let out=[];function rec(i,v){if(v.length===k){out.push(v);return}for(let j=i;j<=a.length-(k-v.length);j++)rec(j+1,v.concat(a[j]))}rec(0,[]);return out};
 let cases=0,repeated=0,overlap=0,divisors=0,goodWitnesses=0,physical=0,chainsTested=0,shiftedCases=0,groupedCases=0,probabilityBlocks=0,bonfChecks=0,productChecks=0,optimizationChecks=0;
 function chains(n){let cs=[[0]];for(let j=0;j<n;j++){let bit=1<<j,next=[];for(let c of cs){next.push(c.concat([c[c.length-1]|bit]));if(c.length>1)next.push(c.slice(0,-1).map(x=>x|bit))}cs=next}return cs}
 for(let r of [2,4,6,8,10,12]){let cs=chains(r-2),seen=new Set;assert(BigInt(cs.length)===C(r-2,(r-2)/2),"central count");for(let ch of cs){assert(pop(ch[0])+pop(ch[ch.length-1])===r-2,"symmetry");for(let i=0;i<ch.length;i++){assert(!seen.has(ch[i]),"partition");seen.add(ch[i]);if(i)assert(pop(ch[i]^ch[i-1])===1&&(ch[i]&ch[i-1])===ch[i-1],"saturated")}chainsTested++}assert(seen.size===1<<(r-2),"cover");
 for(let j=0;j<80;j++){let a=1+j%7,b=a+j%4,w=Array.from({length:r-2},(_,i)=>b+((j*17+i*13)%21)),off=((j*39)%161)-80;let direct=0,split=0;
 for(let s=0;s<(1<<(r-2));s++){let x=off;for(let i=0;i<w.length;i++)if(s>>i&1)x-=2*w[i];let tau=Math.max(0,Math.min(2*a,a+b-Math.abs(x)));direct+=(pop(s)%2?-1:1)*tau;let f=y=>Math.max(0,y);assert(tau===f(x+a+b)-f(x+b-a)-f(x+a-b)+f(x-a-b),"trapezoid")}
 for(let ch of cs){let terms=[];for(let s of ch){let x=off;for(let i=0;i<w.length;i++)if(s>>i&1)x-=2*w[i];let tau=Math.max(0,Math.min(2*a,a+b-Math.abs(x)));terms.push((pop(s)%2?-1:1)*tau)}let nz=terms.map((v,i)=>v?i:-1).filter(i=>i>=0);assert(nz.length<=2&&(nz.length!==2||nz[1]===nz[0]+1),"at most adjacent two");let sum=terms.reduce((a,b)=>a+b,0);assert(Math.abs(sum)<=2*a,"chain amplitude");split+=sum}assert(split===direct&&Math.abs(direct)<=2*a*cs.length,"arbitrary offset");shiftedCases++}}
 function examine(factors,n=null){
 let t=1n,a=1n,B=1n,tau=1n,odd=[],groups=1n;
 for(let [p,e] of factors){p=BigInt(p);t*=p**BigInt(e);a*=p**BigInt(e>>1);tau*=BigInt(2*(e>>1)+1);if(e%2){odd.push(p);B*=p;groups*=BigInt((e>>1)+1)}else groups*=BigInt(e+1)}
 let r=odd.length;if(r<6||r%2)return;
 assert(t===a*a*B&&groups<=tau,"square decomposition");cases++;if(a>1n)repeated++;if(gcd(a,B)>1n)overlap++;
 let num=1n,den=1n;
 function rec(i,d,sg){if(i===factors.length){if(d*d<t){if(sg===1){num*=t;den*=d*d}else{num*=d*d;den*=t}divisors++}return}
 let [p,e]=factors[i],v=1n;p=BigInt(p);for(let j=0;j<=e;j++){rec(i+1,d*v,j%2?-sg:sg);v*=p}}
 rec(0,1n,1);
 let g=gcd(num,den);num/=g;den/=g;
 let m=r/2,p=odd[0],q=odd[1],K=2n*C(r-2,m-1),cap=p**(K*tau);
 assert(num<=den*cap&&den<=num*cap,"exact repeated amplitude");
 const choices=choose(odd.slice(2),m-3);let good=[];
 for(let u of choices){let d=p*q*u.reduce((a,b)=>a*b,1n);if((d*q)**2n<=B){good.push(d);assert((a*d*q)**2n<=t,"physical scale");if(n!==null)assert(a*d*q<=BigInt(n+1),"window scale")}}
 assert(2*good.length>=choices.length,"paired witnesses");assert(K<=12n*BigInt(choices.length),"ratio bound");
 assert(K<=24n*BigInt(good.length),"weighted coverage");goodWitnesses+=good.length;if(n!==null)physical++;
 let ws=factors.map(([p])=>BigInt(p).toString(2).length),T=factors.reduce((s,[p,e],i)=>s+e*ws[i],0),A=0,G=0;
 function direct(i,v,sg){if(i===factors.length){A+=sg*Math.max(0,T-2*v);return}for(let j=0;j<=factors[i][1];j++)direct(i+1,v+j*ws[i],j%2?-sg:sg)}
 direct(0,0,1);let oi=factors.map((x,i)=>x[1]%2?i:-1).filter(i=>i>=0),ct=0;
 function base(i,v,sg){if(i===factors.length){ct++;let s=0;for(let mask=0;mask<1<<r;mask++){let w=v;for(let j=0;j<r;j++)if(mask>>j&1)w+=ws[oi[j]];s+=(pop(mask)%2?-1:1)*Math.max(0,T-2*w)}assert(BigInt(Math.abs(s))<=K*BigInt(ws[oi[0]]),"per base");G+=sg*s;return}
 let e=factors[i][1],step=e%2?2:1,end=e%2?e-1:e;for(let j=0;j<=end;j+=step)base(i+1,v+j*ws[i],j%2?-sg:sg)}
 base(0,0,1);assert(BigInt(ct)===groups&&A===G,"grouped valuation exact");groupedCases++;
 }
 const M=512**2,spf=new Uint32Array(M+1);for(let i=2;i<=M;i++)if(!spf[i]){spf[i]=i;if(i*i<=M)for(let j=i*i;j<=M;j+=i)if(!spf[j])spf[j]=i}
 for(let n=128;n<512;n++)for(let t=n*n+1;t<(n+1)**2;t++){let x=t,f=[];while(x>1){let p=spf[x],e=0;while(x%p===0){x/=p;e++}f.push([p,e])}examine(f,n)}
 for(let j=0;j<80;j++){let r=[6,8,10][j%3],ps=[2,3,5,7,11,13,17,19,23,29,31,37],f=ps.slice(0,r).map((p,i)=>[p,1+2*Number((j+i*7)%11===0)]);if(j%4===0)f.push([ps[r],2]);examine(f)}
 let blocks=[];
 for(let j=0;j<24;j++){let ps=[];for(let p=2+j*23;p<2+(j+1)*23;p++)if(spf[p]===p)ps.push(p);if(!ps.length)continue;
 let D=1n,coef=[1n],mass=rat(0n);for(let p0 of ps){let p=BigInt(p0),g=2n*p-1n,ng=p*p-g;let next=Array(coef.length+1).fill(0n);for(let k=0;k<coef.length;k++){next[k]+=ng*coef[k];next[k+1]+=g*coef[k]}coef=next;D*=p*p;mass=add(mass,rat(g,p*p))}
 assert(coef.reduce((s,v)=>s+v,0n)===D,"distribution");let V=rat(coef[0],D);
 for(let k of [2,4,6]){let U=0n,T=0n;for(let r=0;r<coef.length;r++){let P=0n;for(let i=0;i<=k;i++)P+=(i%2?-1n:1n)*C(r,i);let diff=P-BigInt(r===0);assert(diff>=0n&&diff<=C(r,k),"bonferroni");bonfChecks++;U+=coef[r]*P;T+=coef[r]*C(r,k)}
 assert(U>=coef[0]&&U-coef[0]<=T,"expectation");assert(cmp(rat(T,D),mul(power(mass,k),rat(1n,factorial(k))))<=0,"factorial majorant");probabilityBlocks++;if(k===2)blocks.push({V,U:rat(U,D),T:rat(T,D)})}
 }
 let V=rat(1n),U=rat(1n);for(let b of blocks){V=mul(V,b.V);U=mul(U,b.U)}
 let B=rat(0n);for(let j=0;j<blocks.length;j++){let t=blocks[j].T;for(let i=0;i<blocks.length;i++)if(i!==j)t=mul(t,blocks[i].U);B=add(B,t)}
 assert(cmp(U,V)>=0&&cmp(U,add(V,B))<=0,"product telescoping");productChecks++;
 for(let b of [1,0.01,1e-5])for(let L of [1e3,1e6,1e12,1e24]){let beta=b*Math.log(L)/(4*L);assert(b/beta*Math.log(1/beta)>=2*L,"optimizer exponent");optimizationChecks++}
 return {cases,repeated,overlap,divisors,goodWitnesses,physical,chainsTested,shiftedCases,groupedCases,probabilityBlocks,bonfChecks,productChecks,optimizationChecks};
}
console.log(JSON.stringify(run(),null,2));
