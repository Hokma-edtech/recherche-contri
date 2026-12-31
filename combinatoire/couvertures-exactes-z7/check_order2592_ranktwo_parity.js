// Exact orientation-relaxed screen, order 2592, parity rank two.
// node check_order2592_ranktwo_parity.js
// Counts labelled unordered multisets of unoriented parity values.
// Passing a test is necessary only, and does not construct a binary lift.
function scan(A,B) {
  const D=A, half=D/2, dirs=[];
  for(let x=0;x<A;x++) for(let y=0;y<B;y++) {
    if(!x&&!y) continue;
    const u=(A-x)%A,v=(B-y)%B;
    if(x*B+y<=u*B+v) dirs.push([x,y]);
  }
  const cs=[];
  for(let a=0;a<A;a++) for(let b=0;b<B;b++) {
    if(!a&&!b) continue;
    const ph=dirs.map(([x,y])=>{
      const k=(a*x+b*y*(A/B))%D;
      return Math.min(k,D-k);
    });
    const key=ph.join(",");
    if(!cs.some(c=>c.key===key)) cs.push({key,ph});
  }
  const sel=[], stat={gen:0,three:0,desc:0,half:0,surv:0,thin:0,hist:{},thinHist:{}};
  function visit(start) {
    if(sel.length<7) {
      for(let i=start;i<dirs.length;i++) {
        if(sel.length>=3&&sel[sel.length-3]===i) continue;
        sel.push(i); visit(i); sel.pop();
      }
      return;
    }
    // Generation modulo 2 is equivalent to generation of this 2-group.
    let w=0;
    for(let i of sel) {
      let [x,y]=dirs[i]; const j=(x%2)*2+(y%2);
      if(j) w|=1<<j;
    }
    if((w&(w-1))===0) return;
    stat.gen++;
    let unsafe=0,order=1,hasTriple=false;
    for(let {ph} of cs) {
      let cnt=Array(half+1).fill(0);
      for(let i of sel) cnt[ph[i]]++;
      if(cnt[0]===4&&cnt.some((n,k)=>k>0&&n===3)) hasTriple=true;
      for(let j=0;j<7;j++) {
        const k=ph[sel[j]];
        if(k===0) continue;
        let t=1;
        while((k*t)%D!==0) t*=2;
        let ok=false;
        if(t>=8) ok=cnt[0]===4&&cnt[k]===3;
        else {
          const n=t===4?4:2;
          if(cnt[0]>=n) {
            cnt[k]--; cnt[0]-=n;
            ok=true;
            for(let u=0;u<=half;u++) {
              if(u!==half-u?cnt[u]!==cnt[half-u]:cnt[u]%2!==0) {
                ok=false; break;
              }
            }
            cnt[k]++; cnt[0]+=n;
          }
        }
        if(ok) { unsafe|=1<<j; order=Math.max(order,t); }
      }
    }
    const safe=[];
    for(let j=0;j<7;j++) if(!(unsafe>>j&1)) safe.push(sel[j]);
    if(safe.length>=3) { stat.three++; return; }
    if(safe.length===2&&safe.some(i=>{
      const [x,y]=dirs[i]; return (2*x)%A||(2*y)%B;
    })) { stat.desc++; return; }
    if(order<=2) stat.half++;
    stat.surv++; stat.hist[order]=(stat.hist[order]||0)+1;
    if(hasTriple) {
      stat.thin++; stat.thinHist[order]=(stat.thinHist[order]||0)+1;
    }
  }
  visit(0);
  return {A,B,directions:dirs.length,chars:cs.length,...stat};
}
const results=[scan(16,2),scan(8,4)];
const expected=[
  [218870,190850,15262,10854,1728,176,12758],
  [214144,174264,12360,17904,9456,160,26896]
];
for(let i=0;i<results.length;i++){
  const r=results[i], observed=[r.gen,r.three,r.desc,r.hist[2],r.hist[4],r.hist[8],r.thin];
  if(JSON.stringify(observed)!==JSON.stringify(expected[i])) throw Error("Unexpected census");
}

console.log(JSON.stringify(results,null,2));
