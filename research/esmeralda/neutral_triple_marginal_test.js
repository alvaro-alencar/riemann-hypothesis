// Etapa 60: Node.js, sem dependências. Contagens exatas; logaritmos e kernel em ponto flutuante.
function run(){
  const assert=(x)=>{if(!x)throw Error("assertion failed")};
  assert(7n> (7n**3n)/ (4n**3n)); // exact stronger check below
  assert(7n*4n**3n>7n**3n && 4n**7n<7n**5n);
  assert(1/4<4/15);
  const max=2048**2, sp=new Int32Array(max+1);
  for(let p=2;p<=max;p++)if(!sp[p]){sp[p]=p;if(p*p<=max)for(let q=p*p;q<=max;q+=p)if(!sp[q])sp[q]=p;}
  const mass=()=>({C:0,S:0,B:0,M:0,T:0,U:0,Se:0,Me:0});
  let identities=0,largeChecks=0,exactFits=0,exactFeasible=0,realFits=0,realFeasible=0;
  const out=[];
  function add(a,k,t,p,w){if(k===1){a.C+=w;a.S+=w*Math.log(t);a.Se+=w*(Math.floor(Math.log2(t))+1);}
    if(k===2){a.B+=w;a.M+=w*2*Math.log(p);a.Me+=w*2*(Math.floor(Math.log2(p))+1);}
    if(k===3)a.T+=w;if(k===4)a.U+=w;}
  function fit(a,exact){
    if(!a.M||!a.T||!a.U||!a.C)return false;
    const s=a.S/a.M,h=-a.C/(2*a.T),u=(1.5*a.C-s*a.B)/a.U;
    assert(Math.abs(-a.S+s*a.M)<1e-9*Math.max(1,a.S));
    assert(Math.abs(-a.C-2*h*a.T)<1e-9*Math.max(1,a.C));
    assert(Math.abs(-a.C+s*a.B+h*a.T+u*a.U)<1e-9*Math.max(1,a.C));
    assert(Math.abs(-a.C+s*a.B+u*a.U-a.C/2)<1e-9*Math.max(1,a.C));
    realFits++;const feasible=Math.max(Math.abs(s),Math.abs(h),Math.abs(u))<=1;if(feasible)realFeasible++;
    if(exact){const [C,B,T,U,S,M]=[a.C,a.B,a.T,a.U,a.Se,a.Me].map(BigInt);
      const D=2n*M*T*U, ss=2n*S*T*U, hh=-C*M*U, uu=(3n*C*M-2n*S*B)*T;
      assert(-D*S+ss*M===0n);assert(-D*C-2n*hh*T===0n);
      assert(-D*C+ss*B+hh*T+uu*U===0n);
      assert(2n*(-D*C+ss*B+uu*U)===D*C);
      exactFits++;if([ss,hh,uu].every(v=>-D<=v&&v<=D))exactFeasible++;
    }
    return feasible;
  }
  for(const N of [128,256,512,1024]){
    const a=mass(),b=mass();let localUniform=0,localSmooth=0;
    for(let n=N;n<2*N;n++){
      const x=mass(),y=mass(),H=2*n+1;
      for(let t=n*n+1;t<(n+1)**2;t++){
        let m=t,fs=[],sf=true;
        while(m>1){const p=sp[m];m/=p;if(m%p===0){sf=false;break;}fs.push(p);}
        if(!sf)continue;
        const l=fs.length,p=fs[0],P=fs[l-1],L=P*P>t?1:0;
        let A0=0,Ae=0;
        if(l<=3||L){
          const log=fs.map(q=>Math.floor(Math.log2(q))+1),tot=log.reduce((a,b)=>a+b,0);
          for(let mask=0;mask<(1<<l);mask++){let d=1,e=0,sgn=1;for(let j=0;j<l;j++)if(mask&(1<<j)){d*=fs[j];e+=log[j];sgn=-sgn;}if(d*d<t){A0+=sgn;Ae+=sgn*(tot-2*e);}}
          if(l<=3){assert(A0+2*(1-L)===(l===1?1:0));identities++;}
          if(L&&l>=3){assert(A0===0&&Ae===0);largeChecks++;}
        }
        let k=0;if(l===1)k=1;else if(p**4>n&&l===2)k=2;else if(p**4>n&&l===3)k=L?4:3;
        if(k){const v=(t-n*n)/H,w=30*v*v*(1-v)*(1-v);add(x,k,t,p,1);add(y,k,t,p,w);}
      }
      if(fit(x,true))localUniform++;if(fit(y,false))localSmooth++;
      for(const key of Object.keys(a)){a[key]+=x[key];b[key]+=y[key];}
    }
    function row(m){return {semis:m.B/m.C,logCapacity:m.M/m.S,balanced:2*m.T/m.C,unbalanced:m.U/m.C,massGap:m.S/m.M*m.B/m.C-1.5,unbalancedShift:(1.5-m.S/m.M*m.B/m.C)/(m.U/m.C)};}
    out.push({N,uniform:row(a),smooth:row(b),blockUniformFeasible:fit(a,true),blockSmoothFeasible:fit(b,false),localUniform,localSmooth});
  }
  let U=0,I=0,K=100000;
  for(let i=0;i<K;i++){let u=1/8+(1/4-1/8)*(i+.5)/K;U+=Math.log((1-2*u)**2/u)/(u*(1-u))*(1/8)/K;
    u=1/8+(1/3-1/8)*(i+.5)/K;I+=(u<=1/4?-Math.log(1-2*u):Math.log((1-2*u)/u))/(u*(1-u))*(1/3-1/8)/K;}
  const delta=Math.log(7)/(2*Math.log(7/4))-1.5;
  return {identities,largeChecks,exactFits,exactFeasible,realFits,realFeasible,limit:{U,I,delta,bUnbalanced:1-delta/U},out};
}
console.log(JSON.stringify(run(),null,2));
