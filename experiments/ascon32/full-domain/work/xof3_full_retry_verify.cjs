'use strict';
const a=require('node:assert/strict'),fs=require('node:fs'),A=require('./ascon32_two_block.cjs');
const lines=fs.readFileSync(process.argv[2]||'work/xof3_full_retry_results.jsonl','utf8').split(String.fromCharCode(10));
lines.pop(); // Do not consume a possibly incomplete line from a live writer.
const [p,...rows]=lines.map(JSON.parse);a.equal(p.type,'protocol');a.equal(p.rounds,3);a.equal(p.domain,2**32);
a.deepEqual(p.targets,['0x11111111','0x22222222','0x33333333','0x44444444','0x55555555']);
a.deepEqual(p.orders,{3:[5440970,6349,6508,7100],5:[34304188,1716044]});
for(const part of [3,5])a.equal(p.proofs[part].length,p.orders[part].length);
let k=0;const groups={};
for(const part of [3,5]){
 const methods=part===3?[0,3]:[5],completed=[];
 for(const [i,target] of p.targets.entries()){
  const order=i%2?[...methods].reverse():methods,elapsed=Object.fromEntries(methods.map(m=>[m,0]));let hit=false,tried=0;
  for(const [j,q] of p.orders[part].entries()){
   const proof=p.proofs[part][j];a.equal(proof.q,q);a.deepEqual(proof.sepCross,[0,0,0]);a.ok(proof.mixCross.length===2&&proof.mixCross.every(x=>x>0));
   const {s,m0}=A.prefix(q);a.equal(proof.m0,A.hex(m0));let first;
   for(const method of order){
    if(k===rows.length){console.log({status:'in progress',validatedAttempts:rows.filter(x=>x.type==='attempt').length,completedTargets:rows.filter(x=>x.type==='target').length,verifiedTargets:rows.slice(0,k).filter(x=>x.type==='target'),next:{part,target,q,method}});process.exit(0);}
    const r=rows[k++];a.deepEqual([r.type,r.part,r.target,r.q,r.m0,r.method],['attempt',part,target,q,proof.m0,method]);
    a.ok(Number.isFinite(r.elapsedMs)&&r.elapsedMs>0);
    const domain=2**(32-2*part),block=2**(2*part);a.ok(Number.isInteger(r.assignments)&&r.assignments>0&&r.assignments<=domain);a.ok(Number.isInteger(r.fullChecks)&&r.fullChecks>=0&&r.fullChecks<=r.assignments*block);
    if(r.first){
     const {red,blue}=require('./xof3_secondblock_'+part+'x'+part+'_positions.json');
     const gray=A.bits.flatMap((_,z)=>red.includes(z)||blue.includes(z)?[]:[z]);
     const m=Number(r.first.m)|0, index=cols=>cols.reduce((sum,z,i)=>sum+((m&A.bits[z])?2**i:0),0);
     a.equal(A.hex(m),r.first.m);a.equal(r.first.grayIndex,index(gray));a.equal(r.first.grayIndex+1,r.assignments);
     a.equal(r.first.output,target);a.equal(A.hex(A.permute(A.absorb(s,m))[0]),target);
     if(method===0)a.equal(r.fullChecks,index(gray)*block+index(blue)*2**part+index(red)+1);
    }
    else {a.equal(r.first,null);a.equal(r.assignments,domain);if(method===0)a.equal(r.fullChecks,p.domain);}
    a.equal(r.candidates,method===0?0:r.fullChecks);
    if(r.first)a.ok(r.fullChecks>0);
    if(first!==undefined)a.deepEqual(r.first,first);first=r.first;elapsed[method]+=r.elapsedMs;
   }
   tried++;if(first){hit=true;break;}
  }
  const expected={type:'target',part,target,hit,tried,elapsed};
  if(k===rows.length){console.log({status:'in progress',awaiting:expected});process.exit(0);}a.deepEqual(rows[k++],expected);completed.push(expected);
 }
 groups[part]={hits:completed.filter(r=>r.hit).length,targets:completed.length,meanStoppingMs:Object.fromEntries(methods.map(m=>[m,completed.reduce((s,r)=>s+r.elapsed[m],0)/completed.length]))};
}
if(k===rows.length){console.log({status:'in progress',awaiting:'summary',groups});process.exit(0);}
a.deepEqual(rows[k++],{type:'summary',groups});a.equal(k,rows.length);console.log(JSON.stringify({status:'complete',groups,targets:rows.filter(r=>r.type==='target')},null,2));
