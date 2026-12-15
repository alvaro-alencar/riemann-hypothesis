"use strict";
// Exact parameter arithmetic, lcm multiplicities and directed integral certificates.
function run(){
const ck=(b,m)=>{if(!b)throw Error(m)};
const S=480000n, e=48n;
let budgets=0,unweightedFailures=0;
for(let i=9000n;i<=10000n;i++){
 const u=48n*i,s=220000n-21n*i-e,k=u+2n*s-S+e;
 ck(s>0n&&k>0n,"positive parameters");
 ck(u-k+2n*s===S-e,"truncation");
 ck(19n*u+4n*S+2n*k+44n*s===24n*S-46n*e,"weighted Fourier");
 ck(u+4n*s<2n*S,"prime powers");
 ck(5n*u+6n*s<6n*S,"Granville-Ramare range");
 if(19n*u+4n*S+2n*k+48n*s>=24n*S)unweightedFailures++;
 budgets++;
}
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
let pairs=0,grouped=0;
const D=200,dist=new Map(),dist2=new Map();
const bump=(m,k)=>m.set(k,(m.get(k)||0)+1);
for(let i=1;i<=D;i++)for(let j=1;j<=D;j++){bump(dist,i*j/gcd(i,j));pairs++}
for(let g=1;g<=D;g++)for(let r=1;r*g<=D;r++)for(let s=1;s*g<=D;s++)if(gcd(r,s)===1){bump(dist2,g*r*s);grouped++}
ck(pairs===grouped&&dist.size===dist2.size&&[...dist].every(([k,v])=>dist2.get(k)===v),"lcm grouping");
const N=10000n,P=10n**12n;
function integral(d){
 let lo=0n,hi=0n;for(let j=0n;j<N;j++){
 const num=96n*P, left=d*N+21n*(N-j),right=left-21n;
 lo+=num/left;hi+=(num+right-1n)/right;
 }return {lower:lo.toString(),upper:hi.toString()};
}
const a=integral(40n),b=integral(10n);
ck(BigInt(a.upper)<193n*P/100n,"top .025 below 1.93");
ck(BigInt(b.upper)<518n*P/100n,"top .1 below 5.18");
return {budgets,unweightedFailures,pairs,grouped,distinctLcm:dist.size,rectangles:2*Number(N),scale:P.toString(),eta025:a,eta10:b}
}
console.log(JSON.stringify(run()));
