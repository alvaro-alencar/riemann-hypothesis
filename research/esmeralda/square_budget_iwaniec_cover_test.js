// Esmeralda 146: integer covering and exact square-fold regression.
function run(){
  function check(ok){if(!ok)throw Error("assertion");}
  function rootpow(x,p,q){let target=x**p,lo=0n,hi=x+1n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m**q<=target)lo=m;else hi=m;}return lo;}
  let tiles=0,partitions=0,rootChecks=0,exactWeights=0,foldChecks=0;
  for(const n of [1000n,1000000n,1000000000n,1000000000000n,1000000000000000000n]){
    const H=2n*n+1n;
    for(const a of [1n,2n,7n,31n,101n])for(const M of [1n,7n,19n]){
      let last=n*n/(a*a);
      for(let j=0n;j<M;j++){
        let x=(M*n*n+j*H)/(M*a*a),y=(M*n*n+(j+1n)*H)/(M*a*a);
        check(x===last);last=y;
        for(const [p,q] of [[2n,5n],[49n,100n]]){
          let d=rootpow(x,p,q);check(d>0n&&d**q<=x**p&&(d+1n)**q>x**p);rootChecks++;
          let h=y-x,k=(h+d-1n)/d;
          check(k*d>=h&&k*d<h+d);if(k)check((k-1n)*d<h);tiles++;
        }
      }
      check(last===(n+1n)**2n/(a*a));partitions++;
    }
  }
  const N=251001,spf=new Int32Array(N+1);
  for(let p=2;p<=N;p++)if(!spf[p])for(let j=p;j<=N;j+=p)if(!spf[j])spf[j]=p;
  function factor(t){let fs=[];while(t>1){let p=spf[t],e=0;while(t%p===0){t/=p;e++;}fs.push([p,e]);}return fs;}
  function gcd(a,b){while(b){let c=a%b;a=b;b=c;}return a;}
  function lambdaWeight(t){if(t<2)return 0n;let fs=factor(t);return fs.length===1?BigInt(fs[0][0]):0n;} // positive proxy for log p
  for(let n=20;n<=500;n+=4){
    let H=2*n+1;
    for(let Q of [1,2,6,30,210]){
      let direct=0n,fold=0n;
      for(let t=n*n+1;t<(n+1)**2;t++){
        if(gcd(t,Q)!==1)continue;
        let fs=factor(t),odd=fs.filter(([p,e])=>e%2);
        let j=BigInt(t-n*n),weight=30n*j*j*(BigInt(H)-j)**2n;
        if(odd.length===1){let [p,e]=odd[0],k=(e+1)/2-(fs.length===1?1:0);fold+=weight*BigInt(k*p);}
        for(let a=2;a*a<=t;a++)if(t%(a*a)===0){direct+=weight*lambdaWeight(t/(a*a));}
        foldChecks++;
      }
      check(direct===fold);exactWeights++;
    }
  }
  return {partitions,tiles,rootChecks,exactWeights,foldChecks};
}
console.log(JSON.stringify(run()));
