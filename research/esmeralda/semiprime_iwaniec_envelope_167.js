"use strict";
// Exact arithmetic for constants and coefficient vectors; no asymptotic test.
function run(){
const check=(b,m)=>{if(!b)throw Error(m)};
function den(k,M,i){const d=(1n<<BigInt(k+2))-2n,B=4n*d+2n*BigInt(k)+1n;return [(M-i)*B+2n*(BigInt(k+1)*M-BigInt(k+2)*i),M*B]}
let formulas=0,recurrences=0,squareBarrier=0,folds=0,repeated=0,overlap=0;
for(let k=0;k<16;k++){const d=(1n<<BigInt(k+2))-2n,d1=2n*d+2n;check(d1===(1n<<BigInt(k+3))-2n,"A recurrence denominator");check(2n*d+2n-BigInt(k+2)===d+1n+d-BigInt(k+1),"A recurrence lambda");recurrences+=2;let B=4n*d+2n*BigInt(k)+1n;for(let i=0n;i<1000n;i++){const [num,dem]=den(k,1000n,i);check(num===(B+2n*BigInt(k+3))*(1000n-i)-2n*(2000n-i)&&dem===1000n*B,"Iwaniec transformation");formulas++}}
const M=100n;
for(let i=0n;i<=M;i++)for(let j=0n;j<=M;j++){
check(9n*2n*(M-j)<=2n*(10n*M-2n*j-i),"square-root barrier");squareBarrier++}
const N=10000n,L=40n*N,S=10n**12n;let upper=0n,oldLower=0n;
for(let j=1n;j<=N;j++){const i=17n*j;let [a,b]=den(0,L,i),[c,d]=den(1,L,i);if(c*b>a*d){a=c;b=d}const num=68n*b*S,div=L*a;upper+=(num+div-1n)/div;oldLower+=68n*S/(L-17n*(j-1n))}
check(upper<1924n*S/1000n,"upper certificate");check(oldLower>221n*S/100n,"old lower certificate");
const max=351*351,spf=new Int32Array(max+1);for(let p=2;p<=max;p++)if(!spf[p])for(let t=p;t<=max;t+=p)if(!spf[t])spf[t]=p;
for(let n=15;n<=350;n+=5)for(let t=n*n+1;t<(n+1)*(n+1);t++){let r=t,F=[];while(r>1){let p=spf[r],e=0;while(r%p===0){r/=p;e++}F.push([p,e])}let odd=F.filter(x=>x[1]%2);if(odd.length!==2||odd[1][0]<=n)continue;
let a2=t/(odd[0][0]*odd[1][0]);check(a2*odd[0][0]<=n,"long q");let accum=F.map(()=>0),ex=F.map(()=>0);
function walk(j,d,s){if(d>n)return;if(j===F.length){for(let k=0;k<F.length;k++)accum[k]+=s*(F[k][1]-2*ex[k]);return}
let [p,e]=F[j];for(let v=0,w=d;v<=e;v++,w*=p){ex[j]=v;walk(j+1,w,s*(v%2?-1:1))}}
walk(0,1,1);for(let k=0;k<F.length;k++)check(accum[k]===(F[k][0]===odd[0][0]?F[k][1]+1:0),"exact coefficient vector");folds++;if(a2>1)repeated++;if(odd[0][1]>1)overlap++}
return {recurrences,formulas,squareBarrier,riemannRectangles:Number(N),upperScaled:upper.toString(),oldLowerScaled:oldLower.toString(),scale:S.toString(),folds,repeated,overlap}
}
console.log(JSON.stringify(run()));
