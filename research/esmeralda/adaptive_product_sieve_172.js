"use strict";
function run(){
 const q=(a,b=1n)=>[BigInt(a),BigInt(b)],add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],le=(a,b)=>a[0]*b[1]<=b[0]*a[1],lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
 const ck=(v,s)=>{if(!v)throw Error(s)},one=q(1),two=q(2);let budgets=0;
 for(let m=2;m<=10;m++){
  const B=4n*((1n<<BigInt(2*m))-1n),old=q(1,16n*BigInt(m)*B);
  for(let i=0;i<=20;i++){
   const c=sub(q(1,m),q(i,20*2*m*(2*m+1)));
   const gamma=mul(q(1,2n*B),sub(mul(q(2*m+1,2),c),one));
   ck(le(mul(two,old),gamma),"gamma >= 2 old");
   for(let j=0;j<=20;j++){
    const s=add(mul(q(m),c),mul(q(j,20),sub(one,mul(q(m),c))));
    for(let h=0;h<=20;h++){
     const u=add(c,mul(q(h,20),sub(s,mul(q(m),c)))),v=sub(s,u);
     for(const den of [2,7]){
      const delta=mul(q(1,den),gamma),sigma=sub(add(mul(q(1,2),sub(one,s)),gamma),delta),k=sub(mul(two,gamma),delta);
      const e1=add(sub(s,k),mul(two,sigma));
      const e2=add(add(s,mul(q(1,B),add(sub(sub(two,s),mul(q(2*m+1,2),u)),k))),mul(sub(two,q(2,B)),sigma));
      const e3=add(sub(s,mul(q(1,2),u)),mul(two,sigma));
      ck(le(e1,sub(one,delta))&&le(e2,sub(one,mul(sub(two,q(1,B)),delta))),"errors 1/2");
      ck(lt(e3,one)&&lt(add(add(mul(q(5),u),mul(q(3),v)),mul(q(6),sigma)),q(6)),"error 3/domain");
      ck(lt(q(0),sigma)&&lt(sigma,c)&&lt(q(0),k),"levels");
      budgets++;
     }
    }
   }
  }
 }
 // m=3, epsilon=1/42, c=13/42, L=1/14, gamma=1/6048.
 // exp(11/2)>217: positive Taylor polynomial, rational arithmetic.
 let term=one,total=one;
 for(let k=1;k<=16;k++){term=mul(term,q(11,2*k));total=add(total,term)}
 ck(lt(q(217),total),"log 217 < 11/2");
 const c=q(13,42),L=q(1,14),g=q(1,6048),old=q(1,12096);
 ck(le(add(one,mul(L,q(g[1],2n*g[0]))),q(217))&&le(q(217),add(one,mul(L,q(g[1],2n*g[0])))),"log argument");
 const invc2=q(c[1]*c[1],c[0]*c[0]);
 const upper=mul(mul(mul(q(1,5),mul(L,L)),invc2),q(11,2));
 const oldUpper=mul(mul(mul(q(1,30),mul(mul(L,L),L)),invc2),q(old[1],old[0]));
 ck(lt(upper,q(59,1000))&&lt(q(153,100),oldUpper)&&lt(oldUpper,q(154,100)),"six-factor certificates");
 return {budgets,upperFraction:upper.map(String),oldUpperFraction:oldUpper.map(String),taylorTerms:17};
}
console.log(JSON.stringify(run()));
