'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const {one,exhaustive,targets} = require('./ascon32_transposed_lookup_bitplanes.cjs');
const reference = require('./ascon32_five_targets_quadratic_results.json');
const modes = [0,3,5];
const rounds = [];
for (let round=0;round<2;round++) {
 const runs=[];
 for (let i=0;i<targets.length;i++) {
  const offset=i%modes.length;
  const order=[...modes.slice(offset),...modes.slice(0,offset)];
  if(round)order.reverse();
  for (const mode of order) {
   const run=mode===0?exhaustive(targets[i],2**23):one(mode,targets[i],2**23);
   const expected=reference.runs.find(r=>r.mode===mode&&r.target===run.target);
   assert(run.first);
   assert.deepEqual(run.first,expected.first);
   assert.equal(run.checks,expected.checks);
   runs.push(run);
  }
 }
 const avg=Object.fromEntries(modes.map(mode=>[mode,runs.filter(r=>r.mode===mode).reduce((sum,r)=>sum+r.ms,0)/targets.length]));
 rounds.push({runs,avg});
 console.log(JSON.stringify({round:round+1,avg,ratio:avg[5]/avg[3]}));
}
const avg=Object.fromEntries(modes.map(mode=>[mode,rounds.reduce((sum,r)=>sum+r.avg[mode],0)/rounds.length]));
const result={node:process.version,avg,ratio:avg[5]/avg[3],rounds};
if(process.argv[2])fs.writeFileSync(process.argv[2],JSON.stringify(result,null,2)+String.fromCharCode(10),{flag:'wx'});
console.log(JSON.stringify({avg,ratio:result.ratio}));
