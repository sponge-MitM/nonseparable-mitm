'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const {performance} = require('node:perf_hooks');
const A = require('./ascon32_two_block.cjs');

const q = 5440970;
const red = [1, 6, 8, 11, 14, 17];
const blue = [0, 22, 25];
const gray = A.bits.flatMap((_, i) => red.includes(i) || blue.includes(i) ? [] : [i]);
const union = words => words.reduce((a, b) => a | b, 0);
const support = (s, columns) => union(columns.map(i => union(A.delta(s, A.bits[i]))));

const output = (y, l, p) => l ^ y ^ (y & p);

function setup() {
  const {m0, s} = A.prefix(q);
  const columnMask = list => union(list.map(i => A.bits[i]));
  const one = columnMask([0,1,4,11,13,18,22,23,25]);
  const zero = columnMask([7,17,26]);
  const relation = columnMask([0,5,6,7,11,14,15,17,22,25,26,27]);
  assert.equal(s[1] & (one | zero), one);
  assert.equal((s[3] ^ s[4]) & relation, relation);
  const colored = columnMask([...red, ...blue]);
  assert.equal((s[3] ^ s[4]) & colored, colored);
  assert.equal(support(s, red) & support(s, blue), 0);
  return {m0, s, base: A.round(s, 240),
    rm: A.wordMasks(red), bm: A.wordMasks(blue), gm: A.wordMasks(gray)};
}

function makeSide(masks, s) {
  return {dy: new Int32Array(masks.length), dl: new Int32Array(masks.length),
    dp: new Int32Array(masks.length), df: new Int32Array(masks.length),
    deltas: Array.from(masks, m => A.delta(s, m)), categories: [0, 0, 0]};
}

function fillSide(ctx, side) {
  const {a, y, l, p, f} = ctx;
  let onlyY = 0, onlyP = 0, both = 0;
  for (let i = 0; i < side.deltas.length; i++) {
    const d = side.deltas[i];
    const [x, yy, z, w, v] = A.thirdInput([a[0]^d[0], a[1]^d[1], a[2], a[3]^d[3], a[4]^d[4]]);
    const ll = x ^ z ^ w, pp = x ^ z ^ v;
    const dy = yy ^ y, dp = pp ^ p;
    side.dy[i] = dy;
    side.dl[i] = ll ^ l;
    side.dp[i] = dp;
    side.df[i] = output(yy, ll, pp) ^ f;
    onlyY |= dy & ~dp;
    onlyP |= dp & ~dy;
    both |= dy & dp;
  }
  side.categories[0] = onlyY;
  side.categories[1] = onlyP;
  side.categories[2] = both;
}

function context(base, d) {
  const a = A.xor5(base, d);
  const [x, y, z, w, v] = A.thirdInput(a);
  const l = x ^ z ^ w, p = x ^ z ^ v;
  return {a, y, l, p, f: output(y,l,p)};
}

function mixedBits(r, b) {
  // For these three distinct nonzero (dy, dp) values, the cross term is one
  // exactly when the red and blue categories differ.
  const [a,c,d] = r.categories, [e,f,g] = b.categories;
  return (a & (f | g)) | (c & (e | g)) | (d & (e | f));
}

// Coordinates are MSB-first. Both word targets are fixed by invertible final diffusion.
const S = [17,23,24], N = [0,1];
const sm = S.reduce((m,i)=>m|A.bits[i],0), nm = N.reduce((m,i)=>m|A.bits[i],0);
const sepKey = f => ((f>>>14)&1) | (((f>>>8)&1)<<1) | (((f>>>7)&1)<<2);
const pack = (y,l,p) => ((y>>>29)&4) | ((l>>>30)&2) | ((l^p)>>>31) |
  ((y>>>25)&32) | ((l>>>26)&16) | (((l^p)>>>27)&8);
const W = [new Uint8Array(64),new Uint8Array(64)];
for(let k=0;k<64;k++) for(let t=0;t<2;t++){
  const u=t?0x5c:0xa3;
  W[t][k]=(u>>>(k&7))&(u>>>(k>>>3))&1;
}
function outputKernel(s,base,m){
  return A.outputAfterFirst(base[0]^L0(m&~s[1]),base[1]^L1(m),base[2],
    base[3]^L3(m&~(s[3]^s[4])),base[4]^L4(m&s[1]));
}
const rot=(x,k)=>(x>>>k)|(x<<(32-k));
const L0=x=>x^rot(x,19)^rot(x,28), L1=x=>x^rot(x,29)^rot(x,7),
  L3=x=>x^rot(x,10)^rot(x,17), L4=x=>x^rot(x,7)^rot(x,9);

const L2=x=>x^rot(x,1)^rot(x,6);
function fillFast(ctx, side, combined) {
  const [a,b,c,d,e]=ctx.a;
  for(let i=0;i<side.deltas.length;i++) {
    const q=side.deltas[i];
    const xx=a^q[0]^e^q[4], yy=b^q[1], zz=c^225^yy, ww=d^q[3], vv=e^q[4]^ww;
    const A0=xx^(~yy&zz), B0=yy^(~zz&ww), C0=zz^(~ww&vv), D0=ww^(~vv&xx), E0=vv^(~xx&yy);
    const x=L0(A0^E0), y=L1(B0^A0), z=L2(~C0)^210, w=L3(D0^C0), v=L4(E0);
    const l=x^z^w, p=x^z^v;
    side.df[i]=output(y,l,p)^ctx.f;
    if(combined){side.dy[i]=y^ctx.y;side.dl[i]=l^ctx.l;side.dp[i]=p^ctx.p;}
  }
}

function search(mode,start,end,oracle=false){
  const begin=performance.now();
  const {s,base,rm,bm,gm,m0}=setup();
  const r=makeSide(rm,s), b=makeSide(bm,s);
  const head=new Int8Array(8), next=new Int8Array(rm.length), projected=new Uint8Array(rm.length);
  const hits=[[],[]], first=[null,null], checksByTarget=[0,0];
  const accepted=oracle?[[],[]]:null;
  let checks=0;
  const setupMs=performance.now()-begin;
  for(let j=start;j<end;j++){
    const g=gm[j];
    if(mode===0){
      for(const bv of bm) for(const rv of rm){
        const m=g^rv^bv, o=outputKernel(s,base,m); checks++;
        if(o!==0&&o!==-1)continue;
        assert.equal(A.permute(A.absorb(s,m))[0],o);
        const t=-o, m1=A.hex(m);
        first[t]??={ms:performance.now()-begin,grayIndex:j,m1};
        hits[t].push(m1);
      }
      continue;
    }
    const ctx=context(base,A.delta(s,g));
    fillFast(ctx,r,mode===5); fillFast(ctx,b,mode===5);
    // Both modes use exactly the same three-bit index. The extra filter costs one lookup per pair.
    head.fill(-1);
    for(let i=rm.length-1;i>=0;i--){
      const k=sepKey(r.df[i]); next[i]=head[k]; head[k]=i;
      if(mode===5)projected[i]=pack(r.dy[i],r.dl[i],r.dp[i]);
    }
    for(let bi=0;bi<bm.length;bi++){
      const bk=sepKey(ctx.f^b.df[bi]);
      const bq=mode===5?pack(ctx.y^b.dy[bi],ctx.l^b.dl[bi],ctx.p^b.dp[bi]):0;
      for(let t=0;t<2;t++){
        const w=W[t];
        for(let ri=head[bk^(7*t)];ri!==-1;ri=next[ri]){
          if(mode===5&&!w[projected[ri]^bq])continue;
          const m=g^rm[ri]^bm[bi];
          if(oracle)accepted[t].push(m);
          checksByTarget[t]++; checks++;
          if(outputKernel(s,base,m)!==-t)continue;
          const verified=A.permute(A.absorb(s,m))[0];
          assert.equal(verified,-t|0);
          const m1=A.hex(m);
          first[t]??={ms:performance.now()-begin,grayIndex:j,m1};
          hits[t].push(m1);
        }
      }
    }
  }
  return {mode,q,m0:A.hex(m0),red,blue,gray,sep:S,mix:mode===5?N:[],start,end,domain:(end-start)*rm.length*bm.length,
    setupMs,checks,checksByTarget:mode?checksByTarget:null,first,hits,elapsedMs:performance.now()-begin,accepted};
}
function validate(){
 const {s,base,gm,rm,bm}=setup(), r=makeSide(rm,s), b=makeSide(bm,s);
 for(let k=0;k<64;k++)for(let t=0;t<2;t++){
   const eval3=q=>q&4?1^(q&1):(q>>1)&1;
   assert.equal(W[t][k], Number(eval3(k&7)===t&&eval3(k>>>3)===t));
 }
 for(const j of [0,1,2180,2631908,8227715,gm.length-1]){
   const g=gm[j],ctx=context(base,A.delta(s,g));fillSide(ctx,r);fillSide(ctx,b);
   assert.equal(mixedBits(r,b)&sm,0);assert.equal(mixedBits(r,b)&nm,nm);
   for(const mode of [3,5]){
     const ref=[[],[]], actual=search(mode,j,j+1,true).accepted;
     for(const bv of bm)for(const rv of rm){
       const m=g^rv^bv;
       const [x,y,z,w,v]=A.thirdInput(A.round(A.absorb(s,m),240));
       const f=output(y,x^z^w,x^z^v);
       assert.equal(outputKernel(s,base,m),A.permute(A.absorb(s,m))[0]);
       for(let t=0;t<2;t++)if(((f^-t)&(sm|(mode===5?nm:0)))===0)ref[t].push(m);
     }
     assert.deepEqual(actual,ref);
   }
 }
 const hits=[0,3,5].map(mode=>search(mode,8227715,8227716).hits);
 for(const h of hits)assert(h[1].includes('0x321d239f'));
 console.log('Truth table, exact candidate lists, full output kernel and known hit verified.');
}

// Five reachable fixtures from a fixed seed. The search receives only target words.
const targets=(()=>{
 const {s}=A.prefix(q);let x=0x6a09e667;
 return Array.from({length:5},()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return A.permute(A.absorb(s,x))[0];});
})();
assert.equal(new Set(targets).size,5);
function inverseWord(t){
 const basis=new Int32Array(32), masks=new Int32Array(32);
 for(let i=0;i<32;i++){
  let v=L0(1<<i), m=1<<i;
  while(v){const k=31-Math.clz32(v);if(!basis[k]){basis[k]=v;masks[k]=m;break;}v^=basis[k];m^=masks[k];}
  assert(v);
 }
 let m=0;while(t){const k=31-Math.clz32(t);m^=masks[k];t^=basis[k];}return m;
}
// Round-2 substitution is quadratic. In packed final-S-box inputs Q,
// Q(g+r)+Q(g) = Q(r)+Q(0) + sum of bilinear gray/colored interactions.
const select = w => sepKey(w) | ((w>>>28)&8) | ((w>>>26)&16);
const encode = (y,l,p) => select(y) | (select(l)<<5) | (select(p)<<10);
const f3 = q => (q ^ (q>>>5) ^ (q & (q>>>10))) & 7;
const n6 = q => {
 const y=q, l=q>>>5, p=q>>>10, h=l^p;
 return ((y>>>1)&4)|((l>>>2)&2)|((h>>>3)&1)|((y<<1)&32)|(l&16)|((h>>>1)&8);
};
function quadratic(s,base,columns,masks){
 const value=m=>{const c=context(base,A.delta(s,m));return encode(c.y,c.l,c.p);};
 const origin=value(0), colored=columns.map(i=>A.bits[i]);
 const interaction=gray.map(i=>{
  const g=A.bits[i], vg=value(g);
  return colored.map(c=>value(g^c)^vg^value(c)^origin);
 });
 const stride=columns.length;
 // Increment binary gray index: bit k and all bits below k toggle.
 const update=new Uint16Array(gray.length*stride);
 for(let k=0;k<gray.length;k++)for(let c=0;c<stride;c++)
   update[k*stride+c]=interaction[k][c]^(k?update[(k-1)*stride+c]:0);
 return {stride,update,linear:new Uint16Array(stride),constant:Uint16Array.from(masks,m=>value(m)^origin)};
}
function advance(q,k){
 const off=k*q.stride;
 for(let i=0;i<q.stride;i++)q.linear[i]^=q.update[off+i];
}
function subset(out,v,off){
 out[1]=v[off];out[2]=v[off+1];out[3]=out[1]^out[2];
 out[4]=v[off+2];out[5]=out[1]^out[4];out[6]=out[2]^out[4];out[7]=out[3]^out[4];
}
// For a fixed upper gray index H, Q(H xor L) = Q(H) xor Q(L)
// xor Q(0) xor the bilinear interaction of H and L.
const blockBits=10, blockSize=1<<blockBits, blockMask=blockSize-1;
function grayOrigins(s,base,gm){
 const value=m=>{const c=context(base,A.delta(s,m));return encode(c.y,c.l,c.p);};
 const origin=value(0);
 const lowDelta=Uint16Array.from(gm.subarray(0,blockSize),g=>value(g)^origin);
 const cross=Array.from({length:gray.length-blockBits},(_,k)=>{
  const h=A.bits[gray[blockBits+k]], vh=value(h);
  return Uint16Array.from({length:blockBits},(_,i)=>{
   const l=A.bits[gray[i]];
   return value(h^l)^vh^lowDelta[1<<i];
  });
 });
 const linear=new Uint16Array(blockBits), sums=new Uint16Array(blockSize), out=new Uint16Array(blockSize);
 return function fill(start){
  linear.fill(0);
  for(let hi=start>>>blockBits;hi;hi&=hi-1){
   const term=cross[31-Math.clz32(hi&-hi)];
   for(let i=0;i<blockBits;i++)linear[i]^=term[i];
  }
  const high=value(gm[start]);
  out[0]=high;
  for(let i=1;i<blockSize;i++){
   const bit=i&-i;
   sums[i]=sums[i^bit]^linear[31-Math.clz32(bit)];
   out[i]=high^lowDelta[i]^sums[i];
  }
  return out;
 };
}
// Linear coordinates for each column's red-side gray dependence.
function redMaskTables(model,key,columns){
 const transitions=new Int32Array(gray.length), tables=[], shifts=[];
 let shift=0;
 for(let col=0;col<columns;col++){
  const basis=new Int32Array(18), codes=new Int32Array(18), generators=[];
  shifts.push(shift);
  for(let k=0;k<gray.length;k++){
   let direction=0, code=0;
   for(let bit=0;bit<6;bit++)for(let field=0;field<3;field++)
    direction|=((model.update[6*k+bit]>>>(col+5*field))&1)<<(3*bit+field);
   const original=direction;
   while(direction){
    const pivot=31-Math.clz32(direction);
    if(!basis[pivot]){
     const newBit=1<<generators.length;
     generators.push(original);
     basis[pivot]=direction;codes[pivot]=code^newBit;code=newBit;break;
    }
    direction^=basis[pivot];code^=codes[pivot];
   }
   transitions[k]|=code<<shift;
  }
  const count=1<<generators.length, table=new Int32Array(count*16);
  for(let state=0;state<count;state++){
   let coefficients=0;
   for(let bit=0;bit<generators.length;bit++)if(state&(1<<bit))coefficients^=generators[bit];
   for(let ri=0;ri<64;ri++){
    const constant=model.constant[ri];
    let red=0;
    for(let field=0;field<3;field++)red|=((constant>>>(col+5*field))&1)<<field;
    for(let bit=0;bit<6;bit++)if(ri&(1<<bit))red^=(coefficients>>>(3*bit))&7;
    for(let blue=0;blue<8;blue++){
     const q=red^blue, y=q&1, l=(q>>>1)&1, p=q>>>2;
     if((y^l^(y&p))===((key>>>col)&1))table[16*state+2*blue+(ri>>>5)]|=1<<ri;
    }
   }
  }
  tables.push({table,mask:count-1,shift});
  shift+=generators.length;
 }
 assert(shift<=32);
 return {transitions,tables};
}
// A nibble per column holds twice the 3-bit blue coordinate.
const blueIndexes=Uint32Array.from({length:1<<15},(_,value)=>{
 let indexes=0;
 for(let col=0;col<5;col++){
  const q=value>>>col;
  indexes|=(((q&1)<<1)|((q>>>3)&4)|((q>>>7)&8))<<(4*col);
 }
 return indexes;
});
// The bit transpose is linear, so do it once for each generator and block.
function packedBlueModel(model){
 return {
  stride:model.stride,
  constant:Uint32Array.from(model.constant,x=>blueIndexes[x]),
  update:Uint32Array.from(model.update,x=>blueIndexes[x]),
  linear:new Uint32Array(3)
 };
}
function match3(target,end,collect){
 const mode=3;
 const begin=performance.now(),{s,base,rm,bm,gm}=setup();
 const before=inverseWord(target), key=select(before), columns=mode;
 const redModel=quadratic(s,base,red,rm), blueModel=packedBlueModel(quadratic(s,base,blue,bm));
 const {transitions,tables}=redMaskTables(redModel,key,columns);
 const blueSubsets=new Uint32Array(8);
 const {table:table0,shift:shift0,mask:mask0}=tables[0];
 const {table:table1,shift:shift1,mask:mask1}=tables[1];
 const {table:table2,shift:shift2,mask:mask2}=tables[2];
 let state=0;
 const fillOrigins=grayOrigins(s,base,gm);
 const origins=new Uint32Array(blockSize);
 let checks=0, first=null;
 const accepted=collect?[]:null;
 outer:for(let gi=0;gi<end;gi++){
  const g=gm[gi];
  if(gi){
   const k=31-Math.clz32(gi&-gi);
   state^=transitions[k];
   advance(blueModel,k);
  }
  subset(blueSubsets,blueModel.linear,0);
  if(!(gi&blockMask)){
   const block=fillOrigins(gi);
   for(let i=0;i<blockSize;i++)origins[i]=blueIndexes[block[i]];
  }
  const origin=origins[gi&blockMask];
  const offset0=((state>>>shift0)&mask0)<<4;
  const offset1=((state>>>shift1)&mask1)<<4;
  const offset2=((state>>>shift2)&mask2)<<4;
  for(let bi=0;bi<8;bi++){
   const indexes=origin^blueModel.constant[bi]^blueSubsets[bi];
   const index0=offset0|((indexes>>>0)&14);
   const index1=offset1|((indexes>>>4)&14);
   const index2=offset2|((indexes>>>8)&14);
   const low=table0[index0] & table1[index1] & table2[index2];
   const high=table0[index0+1] & table1[index1+1] & table2[index2+1];
   if(!(low|high))continue;
   const partial=g^bm[bi];
   for(let half=0;half<2;half++){
    let survivors=half?high:low;
    while(survivors){
     const ri=(half<<5)+31-Math.clz32(survivors&-survivors);
     survivors&=survivors-1;
     const m=partial^rm[ri];checks++;
     if(collect)accepted.push(m);
     if(outputKernel(s,base,m)!==target)continue;
     assert.equal(A.permute(A.absorb(s,m))[0],target);
     first??={m1:A.hex(m),grayIndex:gi};
     if(!collect)break outer;
    }
   }
  }
 }
 return {mode,target:A.hex(target),checks,first,ms:performance.now()-begin,accepted};
}

function match5(target,end,collect){
 const mode=5;
 const begin=performance.now(),{s,base,rm,bm,gm}=setup();
 const before=inverseWord(target), key=select(before), columns=mode;
 const redModel=quadratic(s,base,red,rm), blueModel=packedBlueModel(quadratic(s,base,blue,bm));
 const {transitions,tables}=redMaskTables(redModel,key,columns);
 const blueSubsets=new Uint32Array(8);
 const {table:table0,shift:shift0,mask:mask0}=tables[0];
 const {table:table1,shift:shift1,mask:mask1}=tables[1];
 const {table:table2,shift:shift2,mask:mask2}=tables[2];
 const {table:table3,shift:shift3,mask:mask3}=tables[3];
 const {table:table4,shift:shift4,mask:mask4}=tables[4];
 let state=0;
 const fillOrigins=grayOrigins(s,base,gm);
 const origins=new Uint32Array(blockSize);
 let checks=0, first=null;
 const accepted=collect?[]:null;
 outer:for(let gi=0;gi<end;gi++){
  const g=gm[gi];
  if(gi){
   const k=31-Math.clz32(gi&-gi);
   state^=transitions[k];
   advance(blueModel,k);
  }
  subset(blueSubsets,blueModel.linear,0);
  if(!(gi&blockMask)){
   const block=fillOrigins(gi);
   for(let i=0;i<blockSize;i++)origins[i]=blueIndexes[block[i]];
  }
  const origin=origins[gi&blockMask];
  const offset0=((state>>>shift0)&mask0)<<4;
  const offset1=((state>>>shift1)&mask1)<<4;
  const offset2=((state>>>shift2)&mask2)<<4;
  const offset3=((state>>>shift3)&mask3)<<4;
  const offset4=((state>>>shift4)&mask4)<<4;
  for(let bi=0;bi<8;bi++){
   const indexes=origin^blueModel.constant[bi]^blueSubsets[bi];
   const index0=offset0|((indexes>>>0)&14);
   const index1=offset1|((indexes>>>4)&14);
   const index2=offset2|((indexes>>>8)&14);
   const index3=offset3|((indexes>>>12)&14);
   const index4=offset4|((indexes>>>16)&14);
   const low=table0[index0] & table1[index1] & table2[index2] & table3[index3] & table4[index4];
   const high=table0[index0+1] & table1[index1+1] & table2[index2+1] & table3[index3+1] & table4[index4+1];
   if(!(low|high))continue;
   const partial=g^bm[bi];
   for(let half=0;half<2;half++){
    let survivors=half?high:low;
    while(survivors){
     const ri=(half<<5)+31-Math.clz32(survivors&-survivors);
     survivors&=survivors-1;
     const m=partial^rm[ri];checks++;
     if(collect)accepted.push(m);
     if(outputKernel(s,base,m)!==target)continue;
     assert.equal(A.permute(A.absorb(s,m))[0],target);
     first??={m1:A.hex(m),grayIndex:gi};
     if(!collect)break outer;
    }
   }
  }
 }
 return {mode,target:A.hex(target),checks,first,ms:performance.now()-begin,accepted};
}

function one(mode,target,end,collect=false){
 assert(mode===3||mode===5);
 return mode===3?match3(target,end,collect):match5(target,end,collect);
}

function test(){
 validate();const {s,base,rm,bm,gm}=setup();
 const fill=grayOrigins(s,base,gm);
 for(const start of [0,1024,261120,8226816,gm.length-blockSize]){
  const got=fill(start);
  for(let i=0;i<blockSize;i++){
   const c=context(base,A.delta(s,gm[start+i]));
   assert.equal(got[i],encode(c.y,c.l,c.p));
  }
 }
 for(const t of targets)for(const mode of [3,5]){
  const v=inverseWord(t),mask=sm|(mode===5?nm:0),ref=[];
  for(let j=0;j<9;j++)for(const b of bm)for(const r of rm){
   const m=gm[j]^r^b, [x,y,z,w,p]=A.thirdInput(A.round(A.absorb(s,m),240));
   if(!((output(y,x^z^w,x^z^p)^v)&mask))ref.push(m);
  }
  assert.deepEqual(one(mode,t,9,true).accepted,ref);
 }
 console.log('Exact candidate lists verified for five nonconstant targets.');
}
function exhaustive(target,end){
 const begin=performance.now();
 const {s,base,rm,bm,gm}=setup();
 let checks=0;
 for(let grayIndex=0;grayIndex<end;grayIndex++){
  for(let bi=0;bi<bm.length;bi++){
   const partial=gm[grayIndex]^bm[bi];
   for(let ri=0;ri<rm.length;ri++){
    const m=partial^rm[ri];
    checks++;
    if(outputKernel(s,base,m)!==target)continue;
    assert.equal(A.permute(A.absorb(s,m))[0],target);
    return {mode:0,target:A.hex(target),checks,first:{m1:A.hex(m),grayIndex},ms:performance.now()-begin};
   }
  }
 }
 return {mode:0,target:A.hex(target),checks,first:null,ms:performance.now()-begin};
}

if(require.main===module)test();
else module.exports={one,exhaustive,targets};
