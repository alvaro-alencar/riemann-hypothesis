// Fixed-anchor L1 obstruction: exact integer geometry and Euler weights.
// Run: node fixed_anchor_obstruction_test.js
function run(){
  let geom=0, intervals=0, euler=0, subsets=0;
  const T=(x,a,b)=>Math.max(0,Math.min(2*a,a+b-Math.abs(x)));
  function shifted(a,b,rest){
    let terms=[[0,1]];
    for(const r of rest) terms=terms.flatMap(([c,s])=>[[c+r,s],[c-r,-s]]);
    return terms;
  }
  function check(a,b,rest){
    const terms=shifted(a,b,rest), S=a+b+rest.reduce((x,y)=>x+y,0);
    const f=x=>terms.reduce((v,[c,s])=>v+s*T(x-c,a,b),0);
    let twice=0n, old=f(-S);
    for(let x=-S+1;x<=S;x++){
      const v=f(x);
      if(old*v<0)throw Error("sign changes inside unit cell");
      twice+=BigInt(Math.abs(old)+Math.abs(v));old=v;intervals++;
    }
    if(twice!==BigInt(8*a*b)*(2n**BigInt(rest.length)))throw Error("L1");
    geom++;
  }
  for(let a=1;a<=5;a++)for(let b=a;b<=8;b++){
    function rec(rest,last,left){
      if(!left){check(a,b,rest);return;}
      for(let r=2*last;r<=2*last+2;r++)rec([...rest,r],r,left-1);
    }
    for(let k=0;k<=5;k++)rec([],b,k);
  }
  const p=[3,5,7,11,13,17,19,23,29,31].map(BigInt);
  const prod=(a)=>a.reduce((x,y)=>x*y,1n);
  for(let N=1;N<=p.length;N++)for(let k=0;k<=N;k++){
    const groups=new Map();
    for(let mask=0;mask<(1<<N);mask++){
      const chosen=[], weights=[];
      for(let i=0;i<N;i++){
        const yes=!!(mask&(1<<i)); if(yes)chosen.push(i);
        weights.push(yes?2n:p[i]);
      }
      const key=chosen.slice(0,k).join(",");
      groups.set(key,(groups.get(key)||0n)+prod(weights));subsets++;
    }
    let total=0n;
    for(const [key,value] of groups){
      const ids=key===""?[]:key.split(",").map(Number);
      const end=k===0?-1:ids.length===k?ids.at(-1):N-1;
      let expect=1n;
      for(let i=0;i<N;i++)expect*=i>end?p[i]+2n:ids.includes(i)?2n:p[i];
      if(value!==expect)throw Error("Euler grouping");
      total+=value;euler++;
    }
    if(total!==prod(p.slice(0,N).map(r=>r+2n)))throw Error("Euler total");
  }
  return {geom,intervals,euler,subsets};
}
console.log(JSON.stringify(run()));
