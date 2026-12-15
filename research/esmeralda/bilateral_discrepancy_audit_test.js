function run(){
 let seed=18373, cases=0, terms=0, ties=0, empty=0, harmonicChecks=0, maxRatio=0;
 const rand=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m};
 const check=(c,msg)=>{if(!c)throw Error(msg)};
 for(let i=0;i<2400;i++){
  const n=20+rand(231), d=1+rand(12), l1=1+rand(12), l2=1+rand(12);
  const r=Math.ceil(n/d)+rand(Math.max(1,n+2-Math.ceil(n/d))), b=r+rand(n+2-r);
  const s=n*n+rand(2*n+2), t=s+rand((n+1)**2-s+1);
  let floor=0n, brute=0n, harm=0;
  for(let u=Math.floor(r/l1)*l1+l1;u<=b;u+=l1){
   const den=BigInt(d*u*l2), S=BigInt(s), T=BigInt(t);
   const count=T/den-S/den;
   check(count*den===T-S-(T%den)+(S%den),"floor signs");
   if(T%den===0n||S%den===0n)ties++;
   floor+=count; harm+=1/u; terms++;
  }
  for(let v=s+1;v<=t;v++)if(v%d===0){
   for(let u=Math.floor(r/l1)*l1+l1;u<=b;u+=l1)if((v/d)%(u*l2)===0)brute++;
  }
  check(floor===brute,"pair enumeration");
  if(floor===0n)empty++;
  const main=(t-s)/(d*l1*l2)*Math.log(b/r);
  const harmErr=Math.abs((t-s)/(d*l2)*harm-main);
  check(harmErr<=2*(t-s)/(d*l2*r)+1e-10,"harmonic");
  harmonicChecks++; cases++;
  maxRatio=Math.max(maxRatio,Math.abs(Number(floor)-main)/(n**(2/3)*Math.log(2*n)));
 }
 // Rational exponent bookkeeping, common denominator 48.
 check(32+3+12===47,"new exponent");
 check(24+1.5+3<=32,"second term"); // 1/2+1/32+1/16 < 2/3
 return {cases,terms,ties,empty,harmonicChecks,maxRatio};
}
console.log(JSON.stringify(run()));
