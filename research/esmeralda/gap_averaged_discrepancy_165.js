"use strict";
// Etapa 165. Regimes em unidades 1/10000; savings em unidades 1/160000.
// Verificacoes finitas, nao prova de estimativas assintoticas.
function assert(ok,msg){if(!ok)throw Error(msg)}

function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}

function run(){
 const scale=10000, S=1024n;
 const regimes=[[200,290,1400,1200,0],[300,280,1500,1150,65],[400,270,1500,1120,80],[1000,200,1600,1050,0]];
 let inequalities=0,gaps=0,pairs=0,derivatives=0;const results=[];
 for(const [e,s,w,r,a] of regimes){
  const savings=[8*w,4*r,scale-3*e-8*s-2*r,2*(r+w-e),8*scale-16*e-40*s-32*w,8*(scale-e)];
  for(const v of savings){assert(v>=16*s,"saving");inequalities++}
  assert(2*r<scale-e-2*s,"R<M");inequalities++;
  assert(2*w<scale-e-2*s,"short term");inequalities++;
  if(a){assert(4*a<=e && 3*a<s,"transfer");inequalities++}
  results.push({e,s,w,r,a,min:Math.min(...savings),oldGap:2*(r-e),newGap:2*(r+w-e)});
 }
 for(let D=2;D<=256;D++){
  let sum=0n,count=0;
  for(let h=1;h<D;h++){
   const num=S*S*BigInt(D),den=BigInt(h);let u=isqrt(num/den);if(u*u*den<num)u++;
   assert(u*u*den>=num&&(u-1n)*(u-1n)*den<num,"ceil sqrt");sum+=2n*BigInt(D-h)*u;count+=2*(D-h);gaps++;
  }
  assert(count===D*(D-1),"pair count");pairs+=count;assert(sum<=4n*BigInt(D*D)*S,"gap mean");
 }
 for(let D=2;D<=40;D++)for(let l=D;l<2*D;l++)for(let lp=l+1;lp<2*D;lp++){const h=lp-l;assert(4*D*D*h>=h*l*lp&&D*D*h<=h*l*lp,"phase ratio");derivatives++}
 return {inequalities,gaps,pairs,phaseRatios:derivatives,results};
}

if(typeof module!=="undefined")module.exports=run;
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(run()));
