function run(){
 const check=(v)=>{if(!v)throw Error("assertion failed")};
 const S=6000,d=400,k=200,l=840,u=870,target=8*(S-d);
 let budgets=0,maxima=[0,0,0];
 for(let x=S-d;x<=S;x+=20)for(let a=0;a<=d;a+=20)for(let b=0;b<=k;b+=20){
   const e=[8*(x-b-a)-4*l,3*x-5*b-2*a+4*S+2*d+2*l,7*x-7*b-6*a+2*k];
   check(e[1]===8*(x-b-a)+2*(d+b+2*a+2*S-2*x+l)-(x-b-2*a));
   check(e[2]===8*(x-b-a)+2*k-(x-b-2*a));
   e.forEach((v,i)=>{check(v<target);maxima[i]=Math.max(maxima[i],v)});
   budgets++;
 }
 const typeI=8*(S/2+2*d+2*u);
 check(typeI<target&&l<u&&2*u<S-3*d-k);
 check(maxima[0]===8*S-4*l&&maxima[1]===7*S+2*d+2*l&&maxima[2]===7*S+2*k);
 let derivatives=0;
 for(let P=2;P<=30;P++)for(let R=P;R<=P+10;R+=2)
 for(let p=P;p<=2*P;p+=2)for(let q=p+1;q<=2*P;q+=3)for(let r=R;r<=2*R;r+=3){
   const num=2n*BigInt(P)**2n*BigInt(R)**3n, den=BigInt(p)*BigInt(q)*BigInt(r)**3n;
   check(16n*num>=den&&num<=2n*den);derivatives++;
 }
 const N=4096,spf=new Int32Array(N+1),mu=new Int32Array(N+1),lam=new Int32Array(N+1);
 mu[1]=lam[1]=1;
 for(let i=2;i<=N;i++)if(!spf[i])for(let j=i;j<=N;j+=i)if(!spf[j])spf[j]=i;
 for(let i=2;i<=N;i++){let p=spf[i],m=i/p;lam[i]=-lam[m];mu[i]=m%p===0?0:-mu[m]}
 let vaughan=0;
 for(const U of [2,4,8,16,32]){
   const z=new Int32Array(N+1);
   for(let a=1;a<=N;a++)if(mu[a])for(let b=1;a*b<=N;b++)if(mu[b]&&((a<=U&&b<=U)||(a>U&&b>U))){
     const coeff=mu[a]*mu[b]*(a<=U?-1:1);
     for(let m=a*b;m<=N;m+=a*b)z[m]+=coeff;
   }
   for(let m=1;m<=N;m++){check(z[m]+(m<=U?2*mu[m]:0)===mu[m]);vaughan++}
 }
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 let mobile=0;
 for(let Q=1;Q<=64;Q++){
   for(let m=1;m<=N;m++){
     let z=0;
     for(let b=1;b<=Q;b++)if(Q%b===0&&mu[b]!==0&&m%b===0)z+=lam[m/b];
     check(z===(gcd(m,Q)===1?lam[m]:0));mobile++;
   }
 }
 return {budgets,scale:8*S,target,typeI,maxima,derivatives,vaughan,mobile};
}
console.log(JSON.stringify(run()));
