function run(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const lim=2049**2,spf=new Int32Array(lim+1);
 for(let i=2;i<=lim;i++)if(!spf[i]){spf[i]=i;if(i*i<=lim)for(let j=i*i;j<=lim;j+=i)if(!spf[j])spf[j]=i}
 function row(t,n){let u=t,ps=[];while(u>1){const p=spf[u];u/=p;if(u%p===0)return null;ps.push(p)}
 let a=0,b=0,ar=0;const L=ps.reduce((s,p)=>s+Math.floor(Math.log2(p))+1,0);
 function walk(i,d,k,l){if(i===ps.length){if(d*d<t){a+=k*(L-2*l);b+=k;ar+=k*Math.log(t/(d*d))}return}walk(i+1,d,k,l);walk(i+1,d*ps[i],-k,l+Math.floor(Math.log2(ps[i]))+1)}
 walk(0,1,1,0);const prime=ps.length===1,even=ps.length%2===0;assert(even?b===0:prime?a===L:a===0,"projection");
 if(ps.length===3)assert(b===(ps[2]**2<t?-2:0),"triple");
 const h=BigInt(t-n*n),w=h*h*(BigInt(2*n+1)-h)**2n;return {p:ps[0],prime,even,a,b,ar,w}
 }
 const stats={};let projections=0,verified=0,rowsChecked=0;
 for(let n=128;n<=2048;n+=16){
 const rows=[];for(let t=n*n+1;t<(n+1)**2;t++){const r=row(t,n);if(r){rows.push(r);projections++}}
 for(const [key,z] of [["2",2],["5",5],["11",11],["n^.2",n**.2],["n^.35",n**.35],["n^.55",n**.55]]){
 const s=stats[key]??={cases:0,cap2:0,realCap2:0,countFails:0,logFails:0,minCountRatio:Infinity,maxCountRatio:0};s.cases++;
 let S=0n,C=0n,U=0n,V=0n,Sr=0,Ur=0;
 for(const r of rows)if(r.p>z){if(r.prime){S+=r.w*BigInt(r.a);C+=r.w;Sr+=Number(r.w)*r.ar}else if(r.even){U+=r.w*BigInt(Math.abs(r.a));Ur+=Number(r.w)*Math.abs(r.ar)}else V+=r.w*BigInt(Math.abs(r.b))}
 if(C>V)s.countFails++;if(S>U)s.logFails++;
 const ratio=V?Number(C)/Number(V):Infinity;s.minCountRatio=Math.min(s.minCountRatio,ratio);s.maxCountRatio=Math.max(s.maxCountRatio,ratio);
 if(Sr<=Ur*(1+1e-12)&&C<=V)s.realCap2++;
 if(S>U||C>V)continue;s.cap2++;
 const D=(U||1n)*(V||1n);let A=0n,B=0n,AA=0n,BB=0n;
 for(const r of rows)if(r.p>z){
 const weight=r.prime?0n:r.even?D+BigInt(Math.sign(r.a))*S*(V||1n):D+BigInt(Math.sign(r.b))*C*(U||1n);
 assert(weight>=0n&&weight<=2n*D,"cap");A+=D*r.w*BigInt(r.a);B+=D*r.w*BigInt(r.b);AA+=weight*r.w*BigInt(r.a);BB+=weight*r.w*BigInt(r.b);rowsChecked++}
 assert(A===AA&&B===BB,"joint preservation");verified++;
 }
 }
 return {projections,verified,rowsChecked,stats};
}
console.log(JSON.stringify(run(),null,2));
