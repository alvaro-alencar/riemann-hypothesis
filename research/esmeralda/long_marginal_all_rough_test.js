// Etapa 61: execute com Node.js. O corpo run foi executado em V8.
function run() {
  const fact=n=>n<2?1:n*fact(n-1);
  const bin=(n,k)=>fact(n)/(fact(k)*fact(n-k));
  const scale=1000000000000n;
  function upper(r,m,short) {
    let sum=0n,cells=0;
    function rec(left,i,den,coef) {
      if(i===r) {
        if(left!==0)return;
        sum+=(scale*BigInt(coef*8*m)+den-1n)/den;
        cells++; return;
      }
      const cap=short?Math.min(left,3*m-1):left;
      for(let j=0;j<=cap;j++)rec(left-j,i+1,den*BigInt(m+j),coef);
    }
    for(let k=1;k<r;k++){
      let A=0;
      for(let j=0;j<=k;j++)A+=(-1)**j*bin(r,j)*(k-j)**(r-1);
      if(A<=0||!Number.isInteger(A))throw Error("slice");
      rec((8-r)*m-k,0,1n,A);
    }
    return {sum,den:scale*BigInt(fact(r-1)*fact(r)),cells};
  }
  const u4=upper(4,8,true),u5=upper(5,8,false);
  function check(x,msg){if(!x)throw Error(msg);}
  check(1000n*u4.sum<314n*u4.den,"B4");
  check(1000n*u5.sum<33n*u5.den,"B5");
  check(628n*2025n*907200n+264n*2025n*907200n+
    4000n*907200n+66000n*2025n<895n*2025n*907200n,"total");
  const M=4194304,spf=new Int32Array(M+1);
  for(let p=2;p<=M;p++)if(!spf[p]){
    spf[p]=p;
    if(p*p<=M)for(let t=p*p;t<=M;t+=p)if(!spf[t])spf[t]=p;
  }
  let checks=0,four=0,five=0,roughSquareful=0;
  const blocks=[128,256,512,1024].map(N=>({N,C:0,J:0,Cw:0,Jw:0,counts:Array(9).fill(0)}));
  for(let t=2;t<M;t++){
    const n=Math.floor(Math.sqrt(t));
    let x=t,ps=[],sf=true;
    while(x>1){const p=spf[x]; x/=p; if(ps.at(-1)===p)sf=false; ps.push(p);}
    if(!sf){if(n>=128&&ps[0]**4>n)roughSquareful++;continue;}
    const r=ps.length,L=ps[r-1]**2>t?1:0,total=ps.reduce((a,b)=>a+b,0);
    let A0=0,A=0;
    for(let mask=0;mask<(1<<r);mask++){
      let d=1,s=1,v=0;
      for(let j=0;j<r;j++)if(mask&(1<<j)){d*=ps[j];s=-s;v+=ps[j];}
      if(d*d<t){A0+=s;A+=s*(total-2*v);}
    }
    const J=A0+2*(1-L)-(r===1?1:0);
    if(L)check(J===0,"long");
    if(r%2===0)check(A0===0,"even");
    if(r<=3)check(J===0,"small");
    if(r===4){
      const [p,q,a,b]=ps;
      check(J===2*(1-L),"J4");
      check(A===(L?0:p*b<q*a?-4*p:2*(b-p-q-a)),"A4 additive");
      four++;
    }
    if(r===5){check(J>=0&&J<=8,"J5");five++;}
    if(r===7)check(Math.abs(J)<=66,"J7");
    checks++;
    if(n>=128&&ps[0]**4>n){
      const B=blocks.find(b=>n>=b.N&&n<2*b.N);
      if(!B)continue;
      const v=(t-n*n)/(2*n+1),w=30*v*v*(1-v)*(1-v);
      if(r===1){B.C++;B.Cw+=w;}
      B.J+=Math.abs(J);B.Jw+=w*Math.abs(J);B.counts[r]++;
    }
  }
  return {grid:{B4:Number(u4.sum)/Number(u4.den),B5:Number(u5.sum)/Number(u5.den),
    cells4:u4.cells,cells5:u5.cells},checks,four,five,roughSquareful,
    blocks:blocks.map(b=>({...b,ratio:b.J/b.C,ratioSmooth:b.Jw/b.Cw}))};
}
console.log(JSON.stringify(run(),null,2));
