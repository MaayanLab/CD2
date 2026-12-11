import assert from 'node:assert/strict';
import {mountExplorer} from '../components/tutorial/gamma-runtime.mjs';
// Minimal DOM fixture exercises the mounted explorer's rendering and event lifecycle.
class Element extends EventTarget {
 constructor(){super();this.innerHTML='';this.textContent='';this.value='';this.clientWidth=500;this.clientHeight=340;this.dataset={};}
 insertAdjacentHTML(_,value){this.innerHTML+=value}
 querySelectorAll(){return []}
}
let observers=[];
globalThis.ResizeObserver=class{constructor(fn){this.fn=fn;observers.push(this)}observe(){}disconnect(){this.disconnected=true}};
function fixture(){const nodes=new Map();return {nodes,querySelector(selector){if(!nodes.has(selector))nodes.set(selector,new Element());return nodes.get(selector)}}}
const a=fixture(),b=fixture();
const cleanupA=mountExplorer(a,'first'),cleanupB=mountExplorer(b,'second');
const node=(root,id)=>root.querySelector(`[data-explorer-id="${id}"]`);
assert(node(a,'svg').innerHTML.includes('id="first-hd"'));
assert(node(b,'svg').innerHTML.includes('id="second-hd"'));
assert(!/NaN|Infinity/.test(node(a,'svg').innerHTML));
const initial=node(a,'svg').innerHTML;
node(a,'g').value='0';node(a,'g').dispatchEvent(new Event('input'));
assert.equal(node(a,'gv').textContent,'0.00');
assert.equal(node(b,'gv').textContent,'1.00');
assert.notEqual(node(a,'svg').innerHTML,initial);
cleanupA();cleanupB();assert(observers.every(o=>o.disconnected));
node(a,'g').value='0.5';node(a,'g').dispatchEvent(new Event('input'));assert.equal(node(a,'gv').textContent,'0.00');
console.log('PASS native explorer rendering, independent controls, unique SVG IDs, and cleanup');
