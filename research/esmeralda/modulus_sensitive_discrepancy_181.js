function run(){
  const assert=(x)=>{if(!x)throw Error("assertion failed")};
  const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
  const primes=n=>{const p=[];for(let d=2;d*d<=n;d++)if(n%d===0){p.push(d);while(n%d===0)n/=d}if(n>1)p.push(n);return p};
  const cube=x=>x*x*x;
  function floorCubeRatio(A,B){let lo=0n,hi=1n;while(cube(hi)*B<=A)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(cube(m)*B<=A)lo=m;else hi=m}return lo}
  let budgets=0,cuts=0,assignments=0,inclusion=0,gcdChecks=0;
  // All exponents are in units 1/600: beta=30, alpha<=225.
  for(let alpha=0;alpha<=225;alpha++)for(let d=0;d<=alpha;d++){
    assert(600-2*d-4*30>0); // 3 times lower exponent of K
    assert(600-d-2*30>0); // P/l1 growth
    assert(-600+4*30+2*d<0); // 3 times first aggregate exponent
    assert(-1200+12*30+3*d<0); // 4 times second aggregate exponent
    budgets++;
  }
  for(let D of [2n,7n,30n,1000n,100000n,100000000n])for(let n of [10n**24n,10n**30n])for(let l1 of [1n,3n,99n,1000000n,10n**12n])for(let l2 of [1n,5n,101n,1000000n,10n**12n])for(let P of [n/(2n*D),n/D,n/10000n,n]){
    const A=cube(P)*D*l2,B=l1*l1*n*n,K=floorCubeRatio(A,B);
    if(K<1n)continue;
    assert(cube(K)*B<=A&&A<cube(K+1n)*B);
    assert(cube(P)*D*l2<=8n*cube(K)*l1*l1*n*n);
    assert(cube(K)*n*n*l1*l1<=D*l2*cube(P));
    cuts++;
  }
  for(let e=1;e<=300;e++){
    const ps=primes(e);if(ps.reduce((a,b)=>a*b,1)!==e)continue;
    let terms=[[1,1,1]];
    for(const p of ps)terms=terms.flatMap(([a,b,s])=>[[p*a,b,s],[a,p*b,s],[p*a,p*b,-s]]);
    assert(terms.length===3**ps.length);
    for(const [a,b] of terms){assert(a*b>=e&&a*b%e===0&&e%a===0&&e%b===0);assignments++}
    for(let x=1;x<=35;x++)for(let y=1;y<=35;y++){
      const v=terms.reduce((s,[a,b,c])=>s+c*Number(x%a===0&&y%b===0),0);
      assert(v===Number(x*y%e===0));inclusion++;
    }
  }
  for(let i=1;i<=250;i++)for(let j=1;j<=250;j++){
    const g=gcd(i,j),a=i/g,b=j/g,e=i*j/g;
    assert(e===g*a*b&&gcd(a,b)===1&&primes(e).length<=primes(g).length+primes(a).length+primes(b).length);
    gcdChecks++;
  }
  return {budgets,cuts,assignments,inclusion,gcdChecks};
}
console.log(JSON.stringify(run()));
