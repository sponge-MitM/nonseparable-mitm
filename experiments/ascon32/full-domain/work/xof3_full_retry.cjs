'use strict';
// Standalone paired first-hit runner. Full gray is opt-in only; default is a small smoke slice.
const assert=require('node:assert/strict'),fs=require('node:fs'),{performance}=require('node:perf_hooks');
const A=require('./ascon32_two_block.cjs'),J=require('./xof3_factorized_signature_join.cjs');
function makeSearch(part,q){
const cfg=J.CASES[part===3?0:1],n=cfg.n,sep=cfg.sep,mix=cfg.mix;
const targets=[0x11111111,0x22222222,0x33333333,0x44444444,0x55555555],s=A.prefix(q).s,conf=require('./xof3_secondblock_'+n+'x'+n+'_positions.json');
const R=A.wordMasks(conf.red),B=A.wordMasks(conf.blue),G=A.bits.flatMap((_,i)=>conf.red.includes(i)||conf.blue.includes(i)?[]:[i]),grayN=2**G.length;
const start=0,end=grayN;
const bit=(x,z)=>(x>>>(31-z))&1,key=(x,coords)=>coords.reduce((v,z,i)=>v|(bit(x,z)<<i),0);

function word(i){return G.reduce((m,z,j)=>m^((i>>>j)&1?A.bits[z]:0),0)}
function output(m){return A.permute(A.absorb(s,m))[0]}
const pack=(v)=>{let k=0;for(let i=0;i<2;i++){const z=mix[i];k|=(bit(v.y,z)|(bit(v.l,z)<<1)|(bit(v.p,z)<<2))<<(3*i);}return k;};
const tf=x=>(x&1)^((x>>>1)&1)^((x&1)&((x>>>2)&1));
const lut=Uint8Array.from({length:64},(_,x)=>tf(x)|(tf(x>>>3)<<1));
function run(method,target){const startMs=performance.now(),tp=J.invL0(target),wantS=key(tp,sep),wantM=key(tp,mix);let assignments=0,candidates=0,fullChecks=0,first=null;
 const head=new Int32Array(8),next=new Int32Array(R.length),sig=new Uint8Array(R.length);
 for(let gi=start;gi<end;gi++){const g=word(gi);assignments++;
  if(method===0){for(let bi=0;bi<B.length;bi++)for(let ri=0;ri<R.length;ri++){const m=(g^B[bi]^R[ri])|0, got=output(m);fullChecks++;if(got===target){first={grayIndex:gi,m:A.hex(m),output:A.hex(got)};return{method,target:A.hex(target),first,assignments,candidates,fullChecks,elapsedMs:performance.now()-startMs}}}continue}
  const base=J.stateF(s,g), mixed=method===5, baseKey=key(base.f,sep), baseSig=mixed?pack(base):0;
  head.fill(-1);
  for(let ri=R.length-1;ri>=0;ri--){const v=J.stateF(s,g^R[ri]),k=key(v.f,sep)^baseKey;next[ri]=head[k];head[k]=ri;if(mixed)sig[ri]=pack(v)^baseSig;}
  for(let bi=0;bi<B.length;bi++){const v=J.stateF(s,g^B[bi]), bs=mixed?pack(v):0;
   for(let ri=head[wantS^key(v.f,sep)];ri!==-1;ri=next[ri]){if(mixed&&lut[sig[ri]^bs]!==wantM)continue;
    candidates++;const m=(g^B[bi]^R[ri])|0,got=output(m);fullChecks++;
    if(got===target){first={grayIndex:gi,m:A.hex(m),output:A.hex(got)};return{method,target:A.hex(target),first,assignments,candidates,fullChecks,elapsedMs:performance.now()-startMs};}
   }
  }
 }
 return{method,target:A.hex(target),first:null,assignments,candidates,fullChecks,elapsedMs:performance.now()-startMs};}

return {run,output,grayN,R,B,G,conf,sep,mix,targets};
}
const E=require('./xof3_exact_relations.cjs');
const orders={3:[5440970,6349,6508,7100],5:[34304188,1716044]};
function qualify(part,q){
 const k=makeSearch(part,q),ref=A.prefix(orders[part][0]).s,{m0,s}=A.prefix(q);
 const mask=xs=>xs.reduce((a,z)=>a|A.bits[z],0),r=mask(k.conf.red),b=mask(k.conf.blue),both=r|b;
 assert.equal(k.conf.rounds,3);assert.equal(k.conf.sum_delta_r,0);assert.equal(k.conf.sum_delta_b,0);
 assert.equal((s[1]^ref[1])&both,0);assert.equal((s[3]^s[4]^ref[3]^ref[4])&both,0);
 const support=xs=>xs.reduce((a,z)=>A.delta(s,A.bits[z]).reduce((a,v)=>a|v,a),0);
 assert.equal(support(k.conf.red)&support(k.conf.blue),0);
 const cert=E.validate(q,k.conf.red,k.conf.blue,4096),c=cert.FRedBlueCrossMonomialCounts;
 assert(k.sep.every(z=>c[z]===0));assert(k.mix.every(z=>c[z]>0));
 return {q,m0:A.hex(m0),sepCross:k.sep.map(z=>c[z]),mixCross:k.mix.map(z=>c[z]),samples:cert.directRandomAssignments,search:k};
}
const checks=Object.fromEntries([3,5].map(p=>[p,orders[p].map(q=>qualify(p,q))]));
const dest=process.argv[2];
if(dest==='--check'){for(const [part,rows] of Object.entries(checks))for(const {search,...proof} of rows)console.log(JSON.stringify({part,...proof}));process.exit(0);}
assert(dest,'specify a new JSONL output path');
const fd=fs.openSync(dest,'wx');
function record(o){const line=JSON.stringify(o);fs.writeSync(fd,line+'\n');console.log(line);}
try{
 record({type:'protocol',rounds:3,domain:2**32,targets:checks[3][0].search.targets.map(A.hex),orders,proofs:Object.fromEntries(Object.entries(checks).map(([k,v])=>[k,v.map(({search,...p})=>p)]))});
 const totals={};
 for(const part of [3,5]){
  const methods=part===3?[0,3]:[5];totals[part]=[];
  for(const [i,t] of checks[part][0].search.targets.entries()){
   const order=i%2?[...methods].reverse():methods, elapsed=Object.fromEntries(methods.map(m=>[m,0]));let hit=false,tried=0;
   for(const {q,m0,search} of checks[part]){
    tried++;let prior;for(const method of order){const row=search.run(method,t);elapsed[method]+=row.elapsedMs;
     if(row.first)assert.equal(search.output(Number(row.first.m)|0),t);
     else {assert.equal(row.assignments,search.grayN);if(method===0)assert.equal(row.fullChecks,2**32);}
     if(prior)assert.deepEqual(row.first,prior.first);prior=row;record({type:'attempt',part,q,m0,...row});
    }
    if(prior.first){hit=true;break;}
   }
   const row={type:'target',part,target:A.hex(t),hit,tried,elapsed};totals[part].push(row);record(row);
  }
 }
 record({type:'summary',groups:Object.fromEntries(Object.entries(totals).map(([part,rows])=>[part,{hits:rows.filter(r=>r.hit).length,targets:rows.length,meanStoppingMs:Object.fromEntries(Object.keys(rows[0].elapsed).map(m=>[m,rows.reduce((s,r)=>s+r.elapsed[m],0)/rows.length]))}]))});
}finally{fs.closeSync(fd);}
