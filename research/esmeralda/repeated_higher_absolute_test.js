function run(){
 const assert=(b,s)=>{if(!b)throw Error(s)};
 const N=360000,spf=new Int32Array(N+1);for(let i=2;i<=N;i++)if(!spf[i])for(let j=i;j<=N;j+=i)if(!spf[j])spf[j]=i;
 const factor=t=>{let f=[];while(t>1){let p=spf[t],e=0;while(t%p===0){t/=p;e++}f.push([p,e])}return f};
 const divisors=f=>{let v=[[1,1]];for(let [p,e] of f){let out=[],r=1;for(let j=0;j<=e;j++,r*=p)for(let [d,s] of v)out.push([d*r,j%2?-s:s]);v=out}return v};
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 const abs=x=>x<0n?-x:x;
 const gcdB=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 const mul=(a,b,c,d)=>{let u=a*c,v=b*d,g=gcdB(u,v);return [u/g,v/g]};
 const min=(a,b)=>a<b?a:b;
 function split(x){let u=1,b=1;for(let [p,e] of factor(x)){u*=p**Math.floor(e/2);if(e%2)b*=p}return [u,b]}
 let cases=0,divisorTerms=0,groups=0,layers=0,repeated=0,overlap=0,highCutChecks=0,physicalWindows=0,relaxedChecks=0,triples=0,floorChecks=0,densityChecks=0;
 const rows=[];
 for(let n=50;n<600;n++){
   physicalWindows++;let row={n,terms:0,groups:0};
   for(let t=n*n+1;t<(n+1)**2;t++){
     const f=factor(t),odd=f.filter(([p,e])=>e%2).map(([p])=>p);
     if(odd.length<4||odd.length%2)continue;
     const a=f.reduce((v,[p,e])=>v*p**Math.floor(e/2),1);if(a===1)continue;
     repeated++;if(odd.some(p=>a%p===0))overlap++;
     const [p,q]=odd,d=p*q,D=a*a*d;
     const ds=divisors(f);let num=1n,den=1n;const T=BigInt(t);
     for(let [j,sgn] of ds)if(j<=n){let J=BigInt(j)**2n;[num,den]=sgn>0?mul(num,den,T,J):mul(num,den,J,T);divisorTerms++}
     let gn=1n,gd=1n,seen=new Set();
     for(let [U,sig] of ds){
       const evenVal=(x,r)=>{let e=0;while(x%r===0){x/=r;e++}return e%2===0};
       if(!evenVal(U,p)||!evenVal(U,q))continue;
       assert(t%(d*U)===0,"quartet divisibility");const V=t/(d*U);
       let [u,U0]=split(U),[v,V0]=split(V),g=gcd(U0,V0),U1=U0/g,V1=V0/g;
       assert(g*u*v===a&&D*U1*V1===t,"square split");
       assert(gcd(g,odd.reduce((x,y)=>x*y,1))===1,"g coprime kernel");
       assert(gcd(U1,V1)===1&&[...factor(U1),...factor(V1)].every(([r,e])=>e===1&&r>q),"rough complementary squarefree");
       let key=[g,u,v,U1,V1].join(":");assert(!seen.has(key),"unique group");seen.add(key);
       let tn=BigInt(d*min(U,V)),td=BigInt(Math.max(U,V));
       if(tn<td){tn=1n;td=1n} else if(tn>BigInt(p*p)*td){tn=BigInt(p*p);td=1n}
       [gn,gd]=sig>0?mul(gn,gd,tn,td):mul(gn,gd,td,tn);
       for(let k of [1,p,p*p]){
         let active=tn>BigInt(k)*td;
         let u2=BigInt(U)**2n;
         let actual= k<p*p && u2*BigInt(d*d)>T*BigInt(k) && u2*BigInt(k)<T;
         assert(active===actual,"exact layer");
         if(active){
           const scale=BigInt(g*u*u),b1=BigInt(U1)**2n;
           assert(b1*BigInt(d*d)*scale*scale>BigInt(n*n*k),"enlarged lower band");
           assert(b1*scale*scale*BigInt(k)<BigInt((n+1)**2),"enlarged upper band");
           relaxedChecks++;
         }
         layers++;
       }
       groups++;row.groups++;
     }
     assert(num*gd===gn*den,"exact signed quartet sum");
     for(let y of [2,3,5,7,11,19])if(q>y){
       assert(odd.slice(1).every(r=>r>y)&&p*p*p*p<=t,"high q rough and p bound");highCutChecks++;
     }
     cases++;row.terms++;
   }
   if([100,200,300,400,500,599].includes(n))rows.push(row);
 }
 for(let a=2;a<=600;a++){
   let count=0;for(let [g] of divisors(factor(a)))if(factor(g).every(([,e])=>e===1))for(let u=1;u<=a/g;u++)if((a/g)%u===0)count++;
   let cap=factor(a).reduce((s,[,e])=>s*(e+1)*(e+2)/2,1);assert(count<=cap,"triple cap");triples++;
 }
 for(let n of [50,100,200,400])for(let d of [6,10,15])for(let a of [1,2,3])for(let l1 of [1,2,3])for(let l2 of [1,2,5]){
   let D=d*a*a,X=n*n,Y=(n+1)**2,L=Math.max(1,Math.floor(n/d)),R=n;
   let direct=0,floors=0;
   for(let u=L+1;u<=R;u++)if(u%l1===0){
     floors+=Math.floor(Y/(D*u*l2))-Math.floor(X/(D*u*l2));
     for(let v=l2;D*u*v<=Y;v+=l2)if(D*u*v>X)direct++;
   }assert(direct===floors,"reciprocal floors");floorChecks++;
 }
 for(let e of [2,3,5,6,10,15,30,42]){
   let count=0;for(let u=0;u<e;u++)for(let v=0;v<e;v++)if(u*v%e===0)count++;
   let expected=factor(e).reduce((x,[p])=>x*(2*p-1),1);assert(count===expected,"two variable local density");densityChecks++;
 }
 return {cases,repeated,overlap,physicalWindows,divisorTerms,groups,layers,relaxedChecks,highCutChecks,triples,floorChecks,densityChecks,rows};
}
console.log(JSON.stringify(run(),null,2));
