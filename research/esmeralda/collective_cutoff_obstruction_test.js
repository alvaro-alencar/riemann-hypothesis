// Etapa 155: testes finitos; nenhum teste certifica o limite aritmetico.
function run(){
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  function area2(a,b,shifts){
    let terms=[[0,1]];
    for(const c of shifts)terms=terms.flatMap(([s,k])=>[[s+c,k],[s-c,-k]]);
    const f=x=>terms.reduce((sum,[s,k])=>sum+k*Math.max(0,Math.min(2*a,a+b-Math.abs(x-s))),0);
    let A=0n,B=1n, S=a+b+shifts.reduce((x,y)=>x+y,0);
    for(let x=-S;x<S;x++){
      const u=f(x),v=f(x+1);
      let m=BigInt(Math.abs(u)+Math.abs(v)),n=1n;
      if(u*v<0){m=BigInt(u*u+v*v);n=BigInt(Math.abs(u)+Math.abs(v));}
      A=A*n+m*B;B*=n;const g=gcd(A,B);A/=g;B/=g;
    }
    return [A,B];
  }
  let three=0,four=0;
  for(let b=1;b<=14;b++)for(let a=1;a<=b;a++)for(let c=b;c<=30;c++){
    const h=Math.max(0,a+b-c),[A,B]=area2(a,b,[c]);
    check(A===B*BigInt(16*a*b-4*h*h),"three area");
    check(4*b*h*h<=4*a*a*b,"h<=a");
    if(c>=2*b)check(A===B*BigInt(16*a*b),"first gap");
    three++;
    for(const d of [...new Set([3*c,3*c+1,...(c>=2*b?[2*c,2*c+1]:[])])]){
      check(d>=a+b+c,"support gap");
      const [C,D]=area2(a,b,[c,d]);
      check(C*B===2n*A*D,"four disjoint");
      four++;
    }
  }
  let quadrature=0,maxError=0;
  for(const gaps of [[],[1],[2],[1,1],[1,3],[2,3],[2,2]]){
    const k=gaps.length,g=gaps.reduce((x,y)=>x*y,1),shift=Math.log(g),fact=k===2?2:1;
    let sum=0;const step=0.0005;
    for(let j=0;j<40000;j++){
      const x=shift+(j+0.5)*step;
      sum+=2*Math.exp(-2*x)*Math.pow(2*(x-shift),k)/fact*step;
    }
    const err=Math.abs(sum-1/g**2);maxError=Math.max(maxError,err);
    check(err<1e-6,"mass quadrature");quadrature++;
  }
  check(96+87+13===196 && 196*24===49*96,"constant");
  const limit=1000000,composite=new Uint8Array(limit+1),pr=[];
  for(let p=2;p<=limit;p++)if(!composite[p]){pr.push(p);if(p*p<=limit)for(let j=p*p;j<=limit;j+=p)composite[j]=1;}
  function diagnostic(Y,z){
    const ps=pr.filter(p=>p>z&&p<=Y),u=ps.map(Math.log),w=ps.map(p=>2/p),m=ps.length;
    function lower(v){let l=0,r=m;while(l<r){const j=(l+r)>>1;if(u[j]<v-1e-12)l=j+1;else r=j;}return l;}
    const s=new Float64Array(m+1),s3=new Float64Array(m+1),s2=new Float64Array(m+1);
    for(let j=m-1;j>=0;j--)s[j]=s[j+1]+w[j];
    for(let j=m-1;j>=0;j--){s3[j]=s3[j+1]+w[j]*s[lower(3*u[j])];s2[j]=s2[j+1]+w[j]*s[lower(2*u[j])];}
    let P=0,P2=0,b0=0,b1=0,b2=0,all1=0,all2=0,m3=0,m23=0,m22=0;
    const V=Math.log(Y);
    for(let j=0;j<m;j++){
      const t=u[j],v=2*t/(ps[j]*V*V),loss=P2/(4*t),base=P-loss,ix=lower(2*t);
      b0+=v*P;b1+=v*(base*s[j+1]+loss*s[ix]);
      b2+=v*(base*s3[j+1]+loss*s3[ix]+P*(s2[ix]-s3[ix]));
      all1+=v*P*s[j+1];all2+=v*P*(s[j+1]**2)/2;
      m3+=v*P*s3[j+1];m23+=v*P*s3[ix];m22+=v*P*s2[ix];
      P+=t/ps[j];P2+=t*t/ps[j];
    }
    return {Y,z,b0,b1,b2,lower:b0+b1+b2,all1,all2_includes_diagonal:all2,m3,m23,m22};
  }
  return {three,four,quadrature,maxError,diagnostic:[diagnostic(10000,3),diagnostic(100000,3),diagnostic(1000000,3),diagnostic(1000000,10)]};
}
console.log(JSON.stringify(run(),null,2));
