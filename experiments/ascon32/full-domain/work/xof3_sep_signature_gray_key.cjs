'use strict';
// Signature-only benchmark plus an optional order-preserving incremental gray mask.
const assert=require('node:assert/strict'),fs=require('node:fs'),{performance}=require('node:perf_hooks');
const A=require('./ascon32_two_block.cjs'),J=require('./xof3_factorized_signature_join.cjs');
function makeSearch(part,q,fast,incremental,unroll=false){
const cfg=J.CASES[part===3?0:1],n=cfg.n,sep=cfg.sep,mix=cfg.mix;
const targets=[0x11111111,0x22222222,0x33333333,0x44444444,0x55555555],s=A.prefix(q).s,conf=require('./xof3_secondblock_'+n+'x'+n+'_positions.json');
const R=A.wordMasks(conf.red),B=A.wordMasks(conf.blue),G=A.bits.flatMap((_,i)=>conf.red.includes(i)||conf.blue.includes(i)?[]:[i]),grayN=2**G.length;
const start=0,end=grayN;
const scalar=specialized(s);
const stateF=fast?(_,m)=>({f:scalar(m)}):J.stateF;
const bit=(x,z)=>(x>>>(31-z))&1,key=(x,coords)=>coords.reduce((v,z,i)=>v|(bit(x,z)<<i),0);

const [k0,k1,k2]=sep.map(z=>31-z);
const sepKey=unroll?x=>((x>>>k0)&1)|(((x>>>k1)&1)<<1)|(((x>>>k2)&1)<<2):x=>key(x,sep);

function word(i){return G.reduce((m,z,j)=>m^((i>>>j)&1?A.bits[z]:0),0)}
const carry=G.map((_,i)=>G.slice(0,i+1).reduce((m,b)=>m^A.bits[b],0));
function advance(g,i){return g^carry[31-Math.clz32(i&-i)];}
function output(m){return A.permute(A.absorb(s,m))[0]}
const pack=(v)=>{let k=0;for(let i=0;i<2;i++){const z=mix[i];k|=(bit(v.y,z)|(bit(v.l,z)<<1)|(bit(v.p,z)<<2))<<(3*i);}return k;};
const tf=x=>(x&1)^((x>>>1)&1)^((x&1)&((x>>>2)&1));
const lut=Uint8Array.from({length:64},(_,x)=>tf(x)|(tf(x>>>3)<<1));
function run(method,target){const startMs=performance.now(),tp=J.invL0(target),wantS=sepKey(tp),wantM=key(tp,mix);let assignments=0,candidates=0,fullChecks=0,first=null;
 const head=new Int32Array(8),next=new Int32Array(R.length),sig=new Uint8Array(R.length);
 for(let gi=start,g=word(start);gi<end;gi++){if(gi!==start)g=incremental?advance(g,gi):word(gi);assignments++;
  if(method===0){for(let bi=0;bi<B.length;bi++)for(let ri=0;ri<R.length;ri++){const m=(g^B[bi]^R[ri])|0, got=output(m);fullChecks++;if(got===target){first={grayIndex:gi,m:A.hex(m),output:A.hex(got)};return{method,target:A.hex(target),first,assignments,candidates,fullChecks,elapsedMs:performance.now()-startMs}}}continue}
  const base=stateF(s,g), mixed=method===5, baseKey=sepKey(base.f), baseSig=mixed?pack(base):0;
  head.fill(-1);
  for(let ri=R.length-1;ri>=0;ri--){const v=stateF(s,g^R[ri]),k=sepKey(v.f)^baseKey;next[ri]=head[k];head[k]=ri;if(mixed)sig[ri]=pack(v)^baseSig;}
  for(let bi=0;bi<B.length;bi++){const v=stateF(s,g^B[bi]), bs=mixed?pack(v):0;
   for(let ri=head[wantS^sepKey(v.f)];ri!==-1;ri=next[ri]){if(mixed&&lut[sig[ri]^bs]!==wantM)continue;
    candidates++;const m=(g^B[bi]^R[ri])|0,got=output(m);fullChecks++;
    if(got===target){first={grayIndex:gi,m:A.hex(m),output:A.hex(got)};return{method,target:A.hex(target),first,assignments,candidates,fullChecks,elapsedMs:performance.now()-startMs};}
   }
  }
 }
 return{method,target:A.hex(target),first:null,assignments,candidates,fullChecks,elapsedMs:performance.now()-startMs};}

return {run,output,grayN,R,B,G,conf,sep,mix,targets,word,advance,sepKey};
}
function specialized(s){ const [a,b,c,d,e]=s;
 return m=>core(a^m,b,c,d,e);
}
function core(a,b,c,d,e){
 { c^=240; a^=e; c^=b; e^=d;
 const u=a^(~b&c), v=b^(~c&d), w=c^(~d&e), y=d^(~e&a), z=e^(~a&b);
 const x0=u^z; a=x0^(x0>>>19|x0<<13)^(x0>>>28|x0<<4);
 const x1=v^u; b=x1^(x1>>>29|x1<<3)^(x1>>>7|x1<<25);
 const x2=~w; c=x2^(x2>>>1|x2<<31)^(x2>>>6|x2<<26);
 const x3=y^w; d=x3^(x3>>>10|x3<<22)^(x3>>>17|x3<<15);
 const x4=z; e=x4^(x4>>>7|x4<<25)^(x4>>>9|x4<<23);
 }
 { c^=225; a^=e; c^=b; e^=d;
 const u=a^(~b&c), v=b^(~c&d), w=c^(~d&e), y=d^(~e&a), z=e^(~a&b);
 const x0=u^z; a=x0^(x0>>>19|x0<<13)^(x0>>>28|x0<<4);
 const x1=v^u; b=x1^(x1>>>29|x1<<3)^(x1>>>7|x1<<25);
 const x2=~w; c=x2^(x2>>>1|x2<<31)^(x2>>>6|x2<<26);
 const x3=y^w; d=x3^(x3>>>10|x3<<22)^(x3>>>17|x3<<15);
 const x4=z; e=x4^(x4>>>7|x4<<25)^(x4>>>9|x4<<23);
 }
 c^=210; return a^b^c^d^(b&(a^c^e));
}
const protocol={orders:{3:[5440970,6349,6508,7100]},targets:['0x11111111','0x22222222','0x33333333','0x44444444','0x55555555']};
let x=1234567;for(const q of protocol.orders[3]){const s=A.prefix(q).s,f=specialized(s);for(let i=0;i<10000;i++){x^=x<<13;x^=x>>>17;x^=x<<5;assert.equal(f(x),J.stateF(s,x).f);}}
if(process.argv[2]==='--check'){
 const q=protocol.orders[3][0], k=makeSearch(3,q,true,true,true), generic=makeSearch(3,q,true,true,false);let count=0;
 for(let i=0;i<k.G.length;i++)for(const j of [2**i,k.grayN-2**i]){assert.equal(k.advance(k.word(j-1),j),k.word(j));count++;}
 for(let i=0;i<10000;i++){x^=x<<13;x^=x>>>17;x^=x<<5;assert.equal(k.sepKey(x),generic.sepKey(x));const j=1+(x>>>0)%(k.grayN-1);assert.equal(k.advance(k.word(j-1),j),k.word(j));count++;}
 console.log('40000 scalar and '+count+' mask transition checks and 10000 packed key checks passed');process.exit(0);
}
const dest=process.argv[2];assert(dest);
const log=fs.readFileSync('work/xof3_full_retry_results.jsonl','utf8').trim().split(String.fromCharCode(10)).map(JSON.parse);
assert.equal(log.at(-1).type,'summary');const fd=fs.openSync(dest,'wx');
function record(r){const s=JSON.stringify(r);fs.writeSync(fd,s+String.fromCharCode(10));console.log(s);}
try{
 const times=[];
 for(const target of protocol.targets){let total=0,hit=false,tried=0;
  for(const q of protocol.orders[3]){
   const expected=log.find(r=>r.type==='attempt'&&r.method===3&&r.q===q&&r.target===target);assert(expected);
   const actual=makeSearch(3,q,!process.argv.includes('--baseline'),!process.argv.includes('--baseline')&&!process.argv.includes('--signature-only'),!process.argv.includes('--baseline')&&!process.argv.includes('--signature-only')&&!process.argv.includes('--generic-key')).run(3,Number(target)|0);for(const k of ['assignments','first','candidates','fullChecks'])assert.deepEqual(actual[k],expected[k]);
   if(actual.first){const got=A.permute(A.absorb(A.prefix(q).s,Number(actual.first.m)|0))[0];assert.equal(A.hex(got),target);}
   total+=actual.elapsedMs;tried++;record({type:'attempt',q,target,...actual});if(actual.first){hit=true;break;}
  }
  assert(hit);times.push(total);record({type:'target',target,tried,totalMs:total});
 }
 record({type:'summary',targets:times.length,meanMs:times.reduce((a,b)=>a+b,0)/times.length});
}finally{fs.closeSync(fd);}