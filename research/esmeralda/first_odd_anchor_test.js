// Etapa 109: finite exact tests, not an asymptotic proof.
function run() {
  const max=1000000, spf=new Int32Array(max+1);
  for(let p=2;p<=max;p++) if(!spf[p]) for(let j=p;j<=max;j+=p) if(!spf[j]) spf[j]=p;
  function factor(t){const f=[];while(t>1){const p=spf[t];let e=0;do{t/=p;e++;}while(t>1&&t%p===0);f.push([p,e]);}return f;}
  function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
  function lcm(a,b){return a/gcd(a,b)*b;}
  function bgcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
  function blcm(a,b){return a/bgcd(a,b)*b;}
  function check(ok,label){if(!ok)throw Error(label);}
  function data(t){const f=factor(t), odd=f.filter(x=>x[1]%2).map(x=>x[0]);let a=1,T=1;for(const [p,e] of f){a*=p**Math.floor(e/2);T*=2*Math.floor(e/2)+1;}
    if(odd.length<2||odd.length%2)return null;const [p,q]=odd;
    let G=1;for(const [r,e] of f) G*=r===p||r===q?Math.floor(e/2)+1:e+1;
    return {f,odd,a,T,p,q,G};
  }
  function divisors(f,cb,i=0,d=1,sgn=1,ep=0,eq=0,p=0,q=0){if(i===f.length){cb(d,sgn,ep,eq);return;}
    const [r,e]=f[i];for(let j=0,z=1;j<=e;j++,z*=r)divisors(f,cb,i+1,d*z,j%2?-sgn:sgn,r===p?j:ep,r===q?j:eq,p,q);
  }
  let eligible=0,repeated=0,repeatedSemiprimes=0,overlap=0,groups=0,exactRatios=0,longSemiprimes=0,longZero=0;
  for(let t=2;t<=120000;t++){
    const d=data(t);if(!d)continue;eligible++;if(d.a>1){repeated++;if(d.odd.length===2)repeatedSemiprimes++;}
    if(d.odd.some(p=>d.a%p===0))overlap++;
    check(d.G<=d.T*2**(d.odd.length-2),"group cap "+t);
    let an=1n,ad=1n,gn=1n,gd=1n,c=0;
    divisors(d.f,(u,s,ep,eq)=>{
      if(u*u<t){const x=BigInt(t),y=BigInt(u)*BigInt(u);if(s===1){an*=x;ad*=y;}else{an*=y;ad*=x;}}
      if(ep%2||eq%2)return;c++;
      const v=t/(d.p*d.q*u);check(Number.isInteger(v),"group partner");
      let x=BigInt(d.p*d.q)*BigInt(Math.min(u,v)),y=BigInt(Math.max(u,v));
      if(x<y)x=y;
      if(x>BigInt(d.p*d.p)*y)x=BigInt(d.p*d.p)*y;
      if(s===1){gn*=x;gd*=y;}else{gn*=y;gd*=x;}
    },0,1,1,0,0,d.p,d.q);
    check(c===d.G,"group count "+t);groups+=c;
    check(an*gd===ad*gn,"trapezoid ratio "+t);
    const cap=BigInt(d.p)**BigInt(d.T*2**(d.odd.length-1));
    check(an<=ad*cap&&ad<=an*cap,"absolute log cap "+t);exactRatios++;
    const largest=d.f[d.f.length-1][0];
    if(largest*largest>t){
      if(d.odd.length===2){
        check(largest===d.q,"long prime anchor");
        const e=d.f.find(x=>x[0]===d.p)[1];
        check(an===ad*BigInt(d.p)**BigInt(e+1),"long semiprime identity "+t);
        longSemiprimes++;
      }else{check(an===ad,"long prime vanishing "+t);longZero++;}
    }
  }
  function w(n,t){const j=BigInt(t-n*n),h=BigInt(2*n+1);return 30n*j*j*(h-j)*(h-j);}
  function tauSquare(a){return factor(a).reduce((s,x)=>s*(2*x[1]+1),1);}
  let windows=0,physical=0,relaxed=0,mixedRepeated=0,mixedSemiprimes=0;
  for(const n of [64,127,257,511,997])for(const Y of [7,13,23,41])for(const Z of [2,5,7]){
    const lo=n*n,hi=(n+1)**2-1;let K=0,pow=1;while(pow<=Math.floor(hi/(Y+1))){pow*=Y+1;K++;}
    let lhs=0n,rhs=0n;
    for(let t=lo+1;t<=hi;t++){
      const d=data(t);if(!d||d.p>Z||d.q<=Y)continue;physical++;if(d.a>1)mixedRepeated++;if(d.odd.length===2)mixedSemiprimes++;
      check(d.odd.length-1<=K,"rough prime count");
      lhs+=w(n,t)*BigInt(2*d.G*(d.p%13+1));
    }
    for(let a=1;a<=n;a++)for(let p=2;p<=Z;p++)if(spf[p]===p){
      const m=a*a*p;for(let v=Math.floor(lo/m)+1;v<=Math.floor(hi/m);v++){
        if(v>1&&spf[v]<=Y)continue;relaxed++;
        rhs+=w(n,m*v)*BigInt(tauSquare(a)*2**K*(p%13+1));
      }
    }
    check(lhs<=rhs,"weighted relaxation "+[n,Y,Z]);windows++;
  }
  let sieveDiagonals=0,sieveIntervals=0;
  for(let D=2;D<=20;D++){
    const mu=[0],phi=[0];let L=1n,L2=1n;
    for(let e=1;e<=D;e++){const f=factor(e);mu[e]=f.some(x=>x[1]>1)?0:(f.length%2?-1:1);phi[e]=f.reduce((v,x)=>v/x[0]*(x[0]-1),e);if(mu[e])L=blcm(L,BigInt(phi[e]));L2=blcm(L2,BigInt(e));}
    let G=0n;for(let e=1;e<=D;e++)if(mu[e])G+=L/BigInt(phi[e]);
    const den=G*L,xi=Array(D+1).fill(0n);
    for(let e=1;e<=D;e++)if(mu[e]){let s=0n;for(let k=1;k*e<=D;k++)if(mu[k]&&gcd(k,e)===1)s+=L/BigInt(phi[k]);xi[e]=BigInt(mu[e]*e)*(L/BigInt(phi[e]))*s;check(xi[e]<=den&&xi[e]>=-den,"Selberg coefficient");}
    check(xi[1]===den,"Selberg normalization");
    let diag=0n;for(let e=1;e<=D;e++)for(let f=1;f<=D;f++)diag+=xi[e]*xi[f]*(L2/BigInt(lcm(e,f)));
    check(diag*G===den*den*L2*L,"Selberg diagonal "+D);sieveDiagonals++;
    for(let lo=0;lo<=400;lo+=17)for(const h of [1,7,31,80]){
      let count=0,energy=0n;
      for(let v=lo+1;v<=lo+h;v++){if(v===1||spf[v]>D)count++;let s=0n;for(let e=1;e<=D;e++)if(v%e===0)s+=xi[e];energy+=s*s;}
      check(BigInt(count)*den*den<=energy,"sieve majorant");
      check(energy*G<=(BigInt(h)*L+BigInt(D*D)*G)*den*den,"sieve error");
      sieveIntervals++;
    }
  }
  return {limit:120000,eligible,repeated,repeatedSemiprimes,overlap,groups,exactRatios,longSemiprimes,longZero,windows,physical,relaxed,mixedRepeated,mixedSemiprimes,sieveDiagonals,sieveIntervals};
}
console.log(JSON.stringify(run(), null, 2));
