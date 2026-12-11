function run(){
  function assert(v,msg){if(!v)throw Error(msg)}
  const max=24,F=[1n];for(let i=1;i<=max;i++)F.push(F[i-1]*BigInt(i));
  const C=(n,k)=>F[n]/F[k]/F[n-k];
  let cases=0,partitions=0,marked=0,recurrences=0;
  for(let m=2;m<=6;m++){
    const p=[1n],s=[1n];
    for(let n=1;n<=max;n++){
      let a=0n,b=0n;
      for(let j=m;j<=n;j++){const w=C(n-1,j-1)*F[j-1];a+=w*p[n-j];b-=w*s[n-j]}
      p.push(a);s.push(b);
      assert((p[n]+s[n])%2n===0n,"parity");
      recurrences++;
    }
    for(let n=m;n<=max;n++){
      let all=0n,even=0n,odd=0n,tot=0n,sgn=0n;
      function visit(left,lo,parts){
        if(left===0){
          partitions++;
          let den=1n;const mult=new Map();
          for(const j of parts){den*=BigInt(j);mult.set(j,(mult.get(j)||0)+1)}
          for(const k of mult.values())den*=F[k];
          assert(F[n]%den===0n,"cycle count");
          const w=F[n]/den;tot+=w;sgn+=parts.length%2?-w:w;
          let A=0;
          for(let mask=0;mask<(1<<parts.length);mask++){
            let d=0,k=0;
            for(let j=0;j<parts.length;j++)if(mask&(1<<j)){d+=parts[j];k++}
            A+=(k%2?-1:1)*Math.max(n-2*d,0);
          }
          all+=w*BigInt(A);if(parts.length%2)odd+=w*BigInt(A);else even+=w*BigInt(A);
          return;
        }
        for(let j=lo;j<=left;j++)visit(left-j,j,parts.concat(j));
      }
      visit(n,m,[]);
      assert(tot===p[n]&&sgn===s[n],"partition counts");
      let direct=0n;for(let d=0;2*d<=n;d++)direct+=BigInt(n-2*d)*C(n,d)*s[d]*p[n-d];
      assert(direct===all,"centered convolution");
      assert(odd===F[n]&&even===all-F[n],"odd projection");
      cases++;
      for(let d=0;d<n;d++)for(let parity=0;parity<2;parity++){
        const a=p[n-d]+(parity?-s[n-d]:s[n-d]);
        assert(a>=0n&&a%2n===0n,"tagged parity marginal");
        assert(a-p[n-d]===(parity?-s[n-d]:s[n-d]),"tagged difference");marked++;
      }
    }
  }
  return {cases,partitions,marked,recurrences};
}
console.log(JSON.stringify(run(),null,2));
