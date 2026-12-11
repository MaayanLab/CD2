import assert from 'node:assert/strict';
import {parseSignature} from '../lib/signature-input.mjs';
const base=process.env.TEST_BASE_URL||'http://127.0.0.1:3000';
const page=await(await fetch(base)).text();
assert(page.includes('class="gamma-explorer compact"'));
assert(page.includes('class="gamma-explorer"'));
assert(!/<iframe[^>]*chdir-gamma-explorer/.test(page));
assert(page.includes('Run enrichment with your own signature'));
const ids=[...page.matchAll(/ id="(gamma-[^"]+)"/g)].map(m=>m[1]);
assert(ids.length>10);assert.equal(new Set(ids).size,ids.length);
const response=await fetch(base+'/examples/standalone-signature.tsv');assert(response.ok);
const signature=parseSignature(await response.text());
// Deliberately call only PAEA2; no CD2 request or session result is used.
const result=await fetch(base+'/api/paea2',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({signature,libraryId:'KEGG_2026'})});
assert(result.ok,await result.clone().text());const data=await result.json();
assert(data.results.some(r=>r.tested));assert(data.results.every(r=>Number.isFinite(r.pValue)));
console.log(`PASS inline tutorial markup, unique IDs, standalone example and direct PAEA2 at ${base}`);
