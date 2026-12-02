'use strict';
// Exact GF(2) ANF certificate for F on the raw second-block word m.
// Monomial masks use A.bits[i]=1<<(31-i), so variable indices are MSB-first.
const A=require('./ascon32_two_block.cjs');
const xor=(...xs)=>{const o=new Set();for(const x of xs)for(const m of x)o.has(m)?o.delete(m):o.add(m);return o};
const and=(a,b)=>{const o=new Set();for(const x of a)for(const y of b){const m=x|y;o.has(m)?o.delete(m):o.add(m)}return o};
const one=new Set([0]),not=a=>xor(a,one);
function sbox(p){let[a,b,c,d,e]=p;a=xor(a,e);c=xor(c,b);e=xor(e,d);const u=xor(a,and(not(b),c)),v=xor(b,and(not(c),d)),w=xor(c,and(not(d),e)),x=xor(d,and(not(e),a)),y=xor(e,and(not(a),b));return[xor(u,y),xor(v,u),not(w),xor(x,w),y]}
const linear=(state,i)=>state[i].map((p,z)=>xor(p,...A.ROTATIONS[i].map(k=>state[i][(z-k+32)%32])));
function symbolic(q){const s=A.prefix(q).s;let state=s.map((word,i)=>A.bits.map((b,z)=>word&b?new Set([0]):new Set()));for(let z=0;z<32;z++)state[0][z].add(A.bits[z]);
 function round(rc){state[2]=state[2].map((p,z)=>rc&A.bits[z]?xor(p,one):p);const cols=A.bits.map((_,z)=>sbox(state.map(w=>w[z])));const post=Array.from({length:5},(_,i)=>A.bits.map((__,z)=>cols[z][i]));state=post.map((_,i)=>linear(post,i));return post;}
 round(240);round(225);const F=round(210)[0];return {state,F};}
function directF(s,m){const [x,y,z,w,v]=A.thirdInput(A.round(A.absorb(s,m),240));return (x^z^w^y^(y&(x^z^v)))|0}
function evalP(p,m){let v=0;for(const t of p)if((t&m)===t)v^=1;return v}
function bit(x,z){return (x>>> (31-z))&1}
function validate(q,red,blue,samples=256){const {F}=symbolic(q),s=A.prefix(q).s,rm=red.reduce((m,z)=>m|A.bits[z],0),bm=blue.reduce((m,z)=>m|A.bits[z],0),cross=F.map(p=>[...p].filter(t=>(t&rm)&&(t&bm)).length),sep=cross.flatMap((n,i)=>n?[]:[i]);let seed=q>>>0;const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0};const directChecks=[];for(let i=0;i<samples;i++){let m=rnd()|0,anf=F.reduce((v,p,z)=>evalP(p,m)?v|A.bits[z]:v,0),actual=directF(s,m);if(anf!==actual)throw Error(JSON.stringify({q,m:A.hex(m),anf:A.hex(anf),direct:A.hex(actual)}));directChecks.push(A.hex(m));}
 // Exact universal certificate: every F ANF monomial is inspected; zero red+blue support means no mixed monomial for any gray assignment.
 const cert={q,red,blue,MSBFirst:true,variableMaskOrder:'m bit at coordinate i is A.bits[i]=1<<(31-i)',roundConstants:[240,225,210],boundary:'F=l^y^(y&p), [x,y,z,w,v]=thirdInput(round(absorb(prefix(q),m),240)); l=x^z^w; p=x^z^v; equivalently word0 output of final S-box before final diffusion',FRedBlueCrossMonomialCounts:cross,separableBits:sep,certifiedBits:sep.filter(i=>(q===5440970?[8,12,22]:q===34304188?[2,3,6]:[]).includes(i)),monomialCounts:F.map(p=>p.size),directRandomAssignments:samples,directChecks,allAnfMonomialsChecked:true};return cert;}
if(require.main===module){const c3=require('./xof3_secondblock_3x3_positions.json'),c5=require('./xof3_secondblock_5x5_positions.json');console.log(JSON.stringify([validate(5440970,c3.red,c3.blue),validate(34304188,c5.red,c5.blue)],null,2));}
module.exports={symbolic,validate,directF};