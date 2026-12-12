import assert from 'node:assert/strict';
import fs from 'node:fs';
import crypto from 'node:crypto';
const base=process.env.TEST_BASE_URL||'http://127.0.0.1:3000';
async function get(path){const r=await fetch(base+path);assert(r.ok,`${path}: ${r.status}`);return r}
const page=await(await get('/')).text();
for(const value of ['id="benchmarks"','id="packages"','cd2-resource-paper.pdf','/tutorial','Figure 4.'])assert(page.replaceAll('<!-- -->','').includes(value),value);
const data=JSON.parse(fs.readFileSync('lib/cd-tutorial.json','utf8'));
for(const p of data.pages){const body=await(await get('/tutorial/'+p.slug)).text();assert(body.includes('Show code'));assert(body.includes('Ma’ayan Lab'));}
assert.equal((await fetch(base+'/tutorial/not-a-step')).status,404);
const llm=await(await get('/llm.txt')).text();assert.equal(llm,await(await get('/llms.txt')).text());assert(llm.includes('POST /api/cd2')&&llm.includes('POST /api/paea2'));
const manifest=await(await get('/resource-provenance.json')).json();
for(const [path,hash] of Object.entries(manifest.assets)){
 const data=Buffer.from(await(await get('/'+path)).arrayBuffer());
 assert.equal(crypto.createHash('sha256').update(data).digest('hex'),hash,path);
}
const pdf=Buffer.from(await(await get('/paper/cd2-resource-paper.pdf')).arrayBuffer());assert.equal(pdf.subarray(0,5).toString(),'%PDF-');assert(pdf.length>100000);
const text=await(await get('/paper/cd2-resource-paper.md')).text();for(const h of ['Abstract','Introduction','Methods','Results','Discussion','Conclusions','References'])assert(text.includes('## '+h));
console.log(`PASS 10 tutorial routes, missing-route rejection, downloads/checksums, benchmark links, LLM docs and paper at ${base}`);
