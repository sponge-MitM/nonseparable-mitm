'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs');
const parse=p=>{const ls=fs.readFileSync(p,'utf8').split(String.fromCharCode(10));ls.pop();return ls.map(JSON.parse);};
const baseline=parse('work/xof3_full_retry_results.jsonl');
const rows=parse(process.argv[2]);const expected=baseline.filter(r=>r.part===3&&(r.type==='target'||r.type==='attempt'&&r.method===3));
assert.equal(baseline.at(-1).type,'summary');
const sums=[];let total=0,tried=0;
for(let i=0;i<Math.min(expected.length,rows.length);i++){
 const a=rows[i],b=expected[i];assert.equal(a.type,b.type);assert.equal(a.target,b.target);
 if(a.type==='attempt'){
  for(const k of ['q','method','first','assignments','candidates','fullChecks'])assert.deepEqual(a[k],b[k],k);
  assert(Number.isFinite(a.elapsedMs)&&a.elapsedMs>0);total+=a.elapsedMs;tried++;
 }else{
  assert(b.hit);assert.equal(tried,b.tried);assert.equal(a.tried,tried);assert.equal(a.totalMs,total);
  sums.push({target:a.target,seconds:total/1000,tried});total=0;tried=0;
 }
}
let report={status:'in progress',validatedRecords:rows.length,targets:sums};
if(rows.length>expected.length){
 assert.equal(rows.length,expected.length+1);assert.equal(sums.length,5);
 const mean=rows.filter(r=>r.type==='target').reduce((s,r)=>s+r.totalMs,0)/5;
 assert.deepEqual(rows.at(-1),{type:'summary',targets:5,meanMs:mean});
 const g=baseline.at(-1).groups;
 report={...report,status:'complete',meanSeconds:mean/1000,baselineSeconds:g[3].meanStoppingMs[3]/1000,exhaustiveOverVariant:g[3].meanStoppingMs[0]/mean,variantOverFive:mean/g[5].meanStoppingMs[5]};
}
console.log(JSON.stringify(report,null,2));
