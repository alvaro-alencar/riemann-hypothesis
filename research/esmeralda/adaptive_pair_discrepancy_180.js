// Etapa 180: orcamentos racionais e identidade de pisos. Node ou V8.
function run(){
let budgets=0, floors=0, pairs=0;
const assert=(x)=>{if(!x)throw Error("failed")};
// Unidade 1/180; multiplicamos desigualdades por 2 ou 3 quando necessario.
for(let d=0;d<=60;d+=3)for(let p=180-d;p<=180-d/2;p+=1){
  // k = p+d/3-120; k >=20; 2*(p-k) = 360-d-p+k
  const k=p+d/3-120;
  assert(k>=20 && 3*(p-k)===360-d);
  assert(2*(p-k)===360-d-p+k);
  for(let l1=0;l1<=18;l1++)for(let l2=0;l2<=18;l2++){
    assert(2*(d+l2+3*p-360-2*l1)<=180*2-d+36);
    budgets++;
  }
}
// Resto normalizado, unidade 1/180: -2 (primeiro), -18 (segundo).
assert(120+40+18-180===-2);
assert(90+27+45-180===-18);
for(let n=20;n<=90;n+=7)for(let d=2;d<=20;d++){
 const R=Math.floor(n/d); let B=0;
 while(d*(B+1)**2<=(n+1)**2)B++;
 const lo=n*n+Math.floor(n/3), hi=n*n+n;
 for(let l1=1;l1<=5;l1++)for(let l2=1;l2<=5;l2++){
  let count=0, direct=0;
  for(let a=R+1;a<=B;a++)if(a%l1===0){
   count+=Math.floor(hi/(d*a*l2))-Math.floor(lo/(d*a*l2));
   for(let t=lo+1;t<=hi;t++)if(t%(d*a*l2)===0)direct++;
  }
  assert(count===direct); floors++;pairs+=direct;
 }
}
return {budgets,floors,pairs};
}
console.log(JSON.stringify(run()));
