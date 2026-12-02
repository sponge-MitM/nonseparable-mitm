'use strict';
// Two raw full rate blocks, fixed IV, 5 x 32-bit words, three rounds per absorption.
const fs = require('node:fs');
const {performance} = require('node:perf_hooks');
const IV = [0x243f6a88,0x85a308d3,0x13198a2e,0x03707344,0xa4093822];
const TARGETS = [0, -1];
const ROTATIONS = [[19,28],[29,7],[1,6],[10,17],[7,9]];
const bits = Array.from({length:32}, (_,i) => 1 << (31-i));
const hex = x => '0x' + (x >>> 0).toString(16).padStart(8,'0');
const rotate = (x,n) => (x >>> n) | (x << (32-n));
const L0 = x => x ^ rotate(x,19) ^ rotate(x,28);
const L1 = x => x ^ rotate(x,29) ^ rotate(x,7);
const L2 = x => x ^ rotate(x,1) ^ rotate(x,6);
const L3 = x => x ^ rotate(x,10) ^ rotate(x,17);
const L4 = x => x ^ rotate(x,7) ^ rotate(x,9);
function substitute(a,b,c,d,e) {
  a ^= e; c ^= b; e ^= d;
  const A = a ^ (~b & c), B = b ^ (~c & d), C = c ^ (~d & e);
  const D = d ^ (~e & a), E = e ^ (~a & b);
  return [A^E,B^A,~C,D^C,E];
}
function round(s,k) {
  const [a,b,c,d,e] = substitute(s[0],s[1],s[2]^k,s[3],s[4]);
  return [L0(a),L1(b),L2(c),L3(d),L4(e)];
}
const permute = s => round(round(round(s,240),225),210);
const absorb = (s,m) => [s[0]^m,s[1],s[2],s[3],s[4]];
const thirdInput = s => { const t = round(s,225); t[2] ^= 210; return t; };
function outputAfterFirst(a,b,c,d,e) {
  c ^= 225; a ^= e; c ^= b; e ^= d;
  const A = a ^ (~b & c), B = b ^ (~c & d), C = c ^ (~d & e);
  const D = d ^ (~e & a), E = e ^ (~a & b);
  const x = L0(A^E), y = L1(B^A), z = L2(~C)^210, w = L3(D^C), v = L4(E);
  return L0(x ^ y ^ z ^ w ^ (y & (x ^ z ^ v)));
}
function wordMasks(columns) {
  const result = new Int32Array(2 ** columns.length);
  for (let i=1;i<result.length;i++) {
    const low = i & -i;
    result[i] = result[i ^ low] ^ bits[columns[31-Math.clz32(low)]];
  }
  return result;
}
function delta(s,m) {
  // Exact first p_S derivative for a variation m in input word 0.
  return [L0(m & ~s[1]),L1(m),0,L3(m & ~(s[3]^s[4])),L4(m & s[1])];
}
const xor5 = (s,t) => s.map((x,i)=>x^t[i]);
const union = s => s.reduce((x,y)=>x|y,0);
function path(s) {
  // Enforce u3 XOR u4=1 by choosing colored rate coordinates where it holds.
  // Every colored coordinate then reaches only words {1, 0} or {1, 4}.
  const options = bits.map((bit,column) => ({column, cone:union(delta(s,bit))}));
  let best = null, score = -1;
  // Deterministic greedy partitions seeded by each eligible position.
  for (const first of options) {
    for (const second of options) {
      if (first.cone & second.cone) continue;
      const sides = [[first.column],[second.column]], used = [first.cone,second.cone];
      for (const p of options) {
        if (p === first || p === second) continue;
        const a = !(p.cone & used[1]), b = !(p.cone & used[0]);
        if (!a && !b) continue;
        const side = a && (!b || sides[0].length <= sides[1].length) ? 0 : 1;
        sides[side].push(p.column); used[side] |= p.cone;
      }
      const rank = 32*Math.min(sides[0].length,sides[1].length)+sides[0].length+sides[1].length;
      if (rank > score) { score=rank; best={sides, used}; }
    }
  }
  if (!best || Math.min(...best.sides.map(x=>x.length)) < 3) return null;
  const gray = bits.flatMap((_,i)=>best.sides.some(side=>side.includes(i))?[]:[i]);
  return {...best, gray};
}
function prefix(q) {
  const m0=Math.imul(q,0x9e3779b1);
  return {m0,s:permute(absorb(IV,m0))};
}
function discover(start,end,grayBits,file) {
  const begin=performance.now(), hits={};
  let prefixes=0, eligible=0, tested=0;
  outer: for (let q=start;q<end;q++) {
    prefixes++;
    const {m0,s}=prefix(q), p=path(s);
    if (!p) continue;
    eligible++;
    const order=[...p.sides.flat(),...p.gray.slice(0,grayBits)];
    const split=order.length>>>1;
    const low=wordMasks(order.slice(0,split)), high=wordMasks(order.slice(split));
    const d=Array.from({length:4},()=>new Int32Array(low.length));
    for (let i=0;i<low.length;i++) {
      const t=delta(s,low[i]);
      d[0][i]=t[0]; d[1][i]=t[1]; d[2][i]=t[3]; d[3][i]=t[4];
    }
    const base=round(s,240);
    for (let h=0;h<high.length;h++) {
      const [a,b,c,e3,e4]=xor5(base,delta(s,high[h]));
      for (let i=0;i<low.length;i++) {
        const v=outputAfterFirst(a^d[0][i],b^d[1][i],c,e3^d[2][i],e4^d[3][i]);
        if (v!==0 && v!==-1) continue;
        const m1=high[h]^low[i];
        if (permute(absorb(s,m1))[0]!==v) throw Error('output recheck failed');
        if (hits[hex(v)]===undefined) {
          hits[hex(v)]={q,m0:hex(m0),m1:hex(m1),sides:p.sides,gray:p.gray.slice(0,grayBits),tested:tested+i+1,seconds:(performance.now()-begin)/1000};
          console.log(JSON.stringify(hits[hex(v)]));
        }
        if (TARGETS.every(t=>hits[hex(t)]!==undefined)) { tested+=i+1; break outer; }
      }
      tested+=low.length;
    }
  }
  const result={iv:IV.map(hex),start,end,grayBits,prefixes,eligible,tested,seconds:(performance.now()-begin)/1000,hits};
  fs.writeFileSync(file,JSON.stringify(result,null,2)+String.fromCharCode(10),{flag:'wx'});
  console.log(JSON.stringify(result));
}
module.exports={IV,TARGETS,ROTATIONS,bits,hex,substitute,round,permute,absorb,thirdInput,outputAfterFirst,wordMasks,delta,xor5,path,prefix};
if (require.main===module) discover(+process.argv[2],+process.argv[3],+process.argv[4],process.argv[5]);
