// Exact finite check of the weight-three projective directions used
// in the residue-rigidity theorem. Run: node verify-ridge-directions.js
// Working research code for Idriss Olivier Bado; ChatGPT assisted.
const assert = require("node:assert/strict");
const V = [];
for (let i=0;i<7;i++)
 for (let j=i+1;j<7;j++)
  for (let k=j+1;k<7;k++)
   for (const a of [-1,1]) for (const b of [-1,1]) {
    const v=Array(7).fill(0);
    v[i]=1; v[j]=a; v[k]=b; V.push(v);
   }
function canon(w) {
 const r=w.map(x=>((x%3)+3)%3);
 const sign=r.find(x=>x!==0);
 return r.map(x=>(x*sign)%3).join("");
}
const lookup=new Map(V.map(v=>[canon(v),v]));
assert.equal(V.length,140);
assert.equal(lookup.size,140);
const lines=new Set(), units=[1,2,4,5,7,8];
let triples=0, relations=0;
for(let i=0;i<V.length;i++) for(let j=i+1;j<V.length;j++){
 const v=V[i],w=V[j];
 const p=lookup.get(canon(v.map((x,k)=>x+w[k])));
 const q=lookup.get(canon(v.map((x,k)=>x-w[k])));
 // These exhaust the two remaining points of the projective line.
 assert.equal(Boolean(p),Boolean(q));
 for(const u of [p,q].filter(Boolean)){
  triples++;
  // Normalize the coefficient of v to one (all coefficients units).
  for(const b of units) for(const c of units)
   if(v.every((x,k)=>(x+b*w[k]+c*u[k])%9===0)) relations++;
 }
 if(p&&q) lines.add([v,w,p,q].map(canon).sort().join("/"));
}
assert.equal(triples/3,1120);
assert.equal(lines.size,280);
assert.equal(relations,0);
console.log({directions:V.length,dependentTriples:triples/3,
 fullProjectiveLines:lines.size,unitRelationsModulo9:relations});
