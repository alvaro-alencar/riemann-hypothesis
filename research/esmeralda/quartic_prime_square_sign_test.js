function run(){
function check(b){if(!b)throw Error("failed")}
function coeff(xs,es){let L=xs.reduce((s,x,i)=>s+x*es[i],0),A=0;function rec(i,d,k){if(i===xs.length){A+=(k%2?-1:1)*Math.abs(L-2*d);return}for(let j=0;j<=es[i];j++)rec(i+1,d+j*xs[i],k+j)}rec(0,0,0);return A/2}
function core(xs){const a=xs.map(Math.abs).sort((a,b)=>a-b),sign=xs.reduce((s,x)=>s*Math.sign(x),1);return -4*sign*Math.max(0,Math.min(a[0],(a[0]+a[1]+a[2]-a[3])/2))}
let geometry=0,excluded=0,amplitude=0,sharp=0,positive=0;
for(let a=1;a<=24;a++)for(let b=a;b<=24;b++)for(let c=b;c<=24;c++)for(let d=c;d<=24;d++)for(let s=1;s<=24;s++){
const A=coeff([a,b,c,d,s],[1,1,1,1,2]); // square weight s: shift is 2s
const v=2*s;check(A===core([a,b,c,d+v])+core([a,b,c,d-v])-core([a,b,c,d]));geometry++;
if(3*s<=a||d-v>=c){check(A<=0);excluded++}
if(v<=a){check(Math.max(0,A)<=4*Math.max(0,3*v/2-a));amplitude++}
if(a===d&&v<=a){check(A===4*(3*v/2-a));sharp++}
if(A>0)positive++;
}
function ratio(ps,es){let t=ps.reduce((v,p,i)=>v*BigInt(p)**BigInt(es[i]),1n),num=1n,den=1n;function rec(i,d,k){if(i===ps.length){if(d*d<t){if(k%2){num*=d*d;den*=t}else{num*=t;den*=d*d}}return}for(let j=0;j<=es[i];j++)rec(i+1,d*BigInt(ps[i])**BigInt(j),k+j)}rec(0,1n,0);return [num,den,t]}
let primes=[];for(let i=2;i<=400;i++)if(primes.every(p=>p*p>i||i%p))primes.push(i);
let arith=0,arithExcluded=0,arithPositive=0,witness=null;
for(const r of primes.slice(0,20))for(let i=0;i+3<primes.length;i++){
const ps=primes.slice(i,i+4);if(ps.includes(r))continue;
const [num,den,t]=ratio([...ps,r],[1,1,1,1,2]);arith++;
if(BigInt(r)**3n<=BigInt(ps[0])||BigInt(ps[3])>=BigInt(ps[2])*BigInt(r)**2n){check(num<=den);arithExcluded++}
if(num>den){arithPositive++;if(witness===null&&r*r<=ps[0])witness={r,ps,t:String(t)}}
}
return {geometry,excluded,amplitude,sharp,positive,arith,arithExcluded,arithPositive,witness}
}
console.log(JSON.stringify(run(),null,2));
