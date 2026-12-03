(function(root){
const B=['m','kg','s','A','K','mol','cd'];
const v=(...a)=>a.concat([0,0,0,0,0,0,0]).slice(0,7);
const U={m:v(1),kg:v(0,1),g:v(0,1),s:v(0,0,1),A:v(0,0,0,1),K:v(0,0,0,0,1),mol:v(0,0,0,0,0,1),cd:v(0,0,0,0,0,0,1),
N:v(1,1,-2),J:v(2,1,-2),W:v(2,1,-3),Pa:v(-1,1,-2),Hz:v(0,0,-1),C:v(0,0,1,1),V:v(2,1,-3,-1),ohm:v(2,1,-3,-2),F:v(-2,-1,4,2),T:v(0,1,-2,-1),H:v(2,1,-2,-2),Wb:v(2,1,-2,-1),
L:v(3),min:v(0,0,1),h:v(0,0,1),eV:v(2,1,-2),rad:v(),dimensionless:v()};
const SCALE={g:1e-3,L:1e-3,min:60,h:3600,eV:1.602176634e-19};
const PRE={k:1e3,M:1e6,G:1e9,m:1e-3,u:1e-6,n:1e-9,c:1e-2,d:1e-1};
function lookup(name){ if(U[name]) return {d:U[name],f:SCALE[name]||1};
 if(name.length>1&&PRE[name[0]]&&U[name.slice(1)]&&!(name==='min'||name==='mol'&&0)){const b=name.slice(1);return {d:U[b],f:PRE[name[0]]*(SCALE[b]||1)}}
 throw new Error('Unknown unit: '+name)}
const add=(a,b,k)=>a.map((x,i)=>x+k*b[i]);
// parse unit expression: tokens, * / ^ ( ) numbers
function parseUnit(s){ const t=s.replace(/·/g,'*').replace(/\s+/g,'').match(/[A-Za-zµΩ]+|\d+\.?\d*|\^|\*|\/|\(|\)|-/g)||[]; let p=0;
 const peek=()=>t[p],next=()=>t[p++];
 function atom(){let x=next();let r;if(x==='('){r=expr();if(next()!==')')throw new Error('Missing )')}else if(/^\d/.test(x)){r={d:v(),f:+x}}else if(/^[A-Za-zµΩ]/.test(x)){if(x==='Ω')x='ohm';const l=lookup(x);r={d:l.d.slice(),f:l.f}}else throw new Error('Unexpected '+x);
  if(peek()==='^'){next();let sg=1;if(peek()==='-'){next();sg=-1}const e=sg*+next();r={d:r.d.map(x=>x*e),f:Math.pow(r.f,e)}}return r}
 function term(){let r=atom();while(peek()==='*'||peek()==='/'){const o=next();const b=atom();r={d:add(r.d,b.d,o==='*'?1:-1),f:o==='*'?r.f*b.f:r.f/b.f}}return r}
 function expr(){return term()}
 const r=expr();if(p<t.length)throw new Error('Unexpected '+t[p]);return r}
function show(d){const n=[],dn=[];d.forEach((e,i)=>{if(e>0)n.push(B[i]+(e>1?'^'+e:''));if(e<0)dn.push(B[i]+(e<-1?'^'+(-e):''))});if(!n.length&&!dn.length)return 'dimensionless';return (n.join('·')||'1')+(dn.length?'/'+dn.join('·'):'')}
const same=(a,b)=>a.every((x,i)=>x===b[i]);
// check: each side is sum of terms separated by + / - at depth 0; every term must have same dimension
// quantity map: {F:'N', m:'kg', a:'m/s^2'}; expression over symbols with * / ^ + - ( ) and numbers
function dimOfExpr(expr,vars){ const t=expr.replace(/\s+/g,'').match(/[A-Za-z_]\w*|\d+\.?\d*|\^|\*|\/|\(|\)|\+|-/g)||[];let p=0;const peek=()=>t[p],next=()=>t[p++];
 const fn={sqrt:d=>d.map(x=>x/2)};
 function atom(){let x=next();let d;if(x==='('){d=sum();if(next()!==')')throw new Error('Missing )')}else if(/^\d/.test(x))d=v();else if(x==='-'){d=atom()}else if(/^[A-Za-z_]/.test(x)){if(fn[x]&&peek()==='('){next();const i=sum();next();d=fn[x](i)}else if(['pi','e'].includes(x)&&!vars[x])d=v();else{if(!(x in vars))throw new Error('No unit given for '+x);d=parseUnit(vars[x]).d}}else throw new Error('Unexpected '+(x||'end'));
  if(peek()==='^'){next();let sg=1;if(peek()==='-'){next();sg=-1}const e=sg*+next();d=d.map(x=>x*e)}return d}
 function term(){let d=atom();while(peek()==='*'||peek()==='/'){const o=next();const b=atom();d=add(d,b,o==='*'?1:-1)}return d}
 function sum(){let d=term();while(peek()==='+'||peek()==='-'){const o=next();const b=term();if(!same(d,b))throw new Error(`Cannot ${o==='+'?'add':'subtract'} ${show(d)} and ${show(b)}`);}return d}
 const r=sum();if(p<t.length)throw new Error('Unexpected '+t[p]);return r}
function check(equation,vars){const [l,r,...x]=equation.split('=');if(r===undefined||x.length)throw new Error('Need exactly one =');
 const a=dimOfExpr(l,vars),b=dimOfExpr(r,vars);return {ok:same(a,b),left:show(a),right:show(b)}}
function convert(value,from,to){const a=parseUnit(from),b=parseUnit(to);if(!same(a.d,b.d))throw new Error(`Incompatible: ${show(a.d)} vs ${show(b.d)}`);return value*a.f/b.f}
const api={parseUnit,show,check,convert,dimOfExpr};
if(typeof module!=='undefined')module.exports=api;else root.Dimensio=api;
})(this);
