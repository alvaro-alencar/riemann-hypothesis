function run(){
  function ok(x,msg){if(!x)throw Error(msg)}
  const C=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return Math.round(a)};
  const pc=x=>{let v=0;while(x){x&=x-1;v++}return v};
  const sums=a=>{const s=[0];for(const x of a){const n=s.length;for(let i=0;i<n;i++)s.push(s[i]+x)}return s};
  const centered=a=>{const L=a.reduce((s,x)=>s+x,0);return sums(a).reduce((v,t,i)=>v+(-1)**pc(i)*Math.max(0,L-2*t),0)};
  const tent=(a,b,x)=>Math.max(0,Math.min(2*a,a+b-Math.abs(x)));
  const paired=a=>{const b=a.slice(2),L=b.reduce((s,x)=>s+x,0);return sums(b).reduce((v,t,i)=>v+(-1)**pc(i)*tent(a[0],a[1],L-2*t),0)};
  function chains(n){let ch=[[0]];for(let j=0;j<n;j++){let c=[];for(const row of ch){const h=1<<j;c.push([...row,row.at(-1)|h]);if(row.length>1)c.push(row.slice(0,-1).map(s=>s|h))}ch=c}return ch}
  let chainCases=0,chainVertices=0;
  for(let n=0;n<=12;n++){const ch=chains(n),seen=new Set();ok(ch.length===C(n,Math.floor(n/2)),"count");
    for(const row of ch){ok(pc(row[0])+pc(row.at(-1))===n,"symmetry");for(let i=0;i<row.length;i++){const x=row[i];ok(!seen.has(x),"partition");seen.add(x);if(i)ok((row[i-1]&x)===row[i-1]&&pc(x)===pc(row[i-1])+1,"saturated")}}ok(seen.size===2**n,"coverage");chainVertices+=seen.size;chainCases++}
  let tuples=0,subsetCases=0,sharp=0;
  function each(r,max,fn,a=[]){if(a.length===r){fn(a);return}for(let x=a.at(-1)||1;x<=max;x++)each(r,max,fn,[...a,x])}
  for(const r of [2,4,6,8,10]){
    const m=r/2;
    each(r,5,a=>{
      const v=centered(a), bound=2*a[0]*C(r-2,m-1);
      ok(v===paired(a),"tent identity");ok(Math.abs(v)<=bound,"sharp bound");
      const t=a.slice(2),L=t.reduce((s,x)=>s+x,0),ss=sums(t);
      for(const row of chains(r-2)){
        const q=row.reduce((s,i)=>s+(-1)**pc(i)*tent(a[0],a[1],L-2*ss[i]),0);
        ok(Math.abs(q)<=2*a[0],"chain bound");
      }
      tuples++;
      if(m>=2){
        const k=m-1,all=a.reduce((s,x)=>s+x,0);let hits=0,tot=0;
        for(const [i,d] of sums(a).entries())if((i&1)&&pc(i)===k){tot++;if(4*m*d<=(2*m-1)*all)hits++}
        ok(tot===C(2*m-1,m-2)&&4*m*hits>=tot,"multiplicity");subsetCases++;
      }
    });
    for(let a=1;a<=5;a++){ok(centered(Array(r).fill(a))===(-1)**(m-1)*2*a*C(r-2,m-1),"equality");sharp++}
  }
  const negative=[1,1,1,1,1,3];ok(centered(negative)===-4,"six factor counterexample");
  let ratios=0;
  for(let m=2;m<=20;m++){ok(C(2*m-2,m-1)<=C(2*m-1,m-2)*2,"binomial ratio");ratios++}
  return {groups:5,chainCases,chainVertices,tuples,subsetCases,sharp,ratios,negative:centered(negative)};
}
console.log(JSON.stringify(run(), null, 2));
