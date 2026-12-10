import assert from 'node:assert/strict';
import {cd2,paea2} from '../lib/analysis.mjs';
const origin=process.env.TEST_BASE_URL||'http://127.0.0.1:3000';
const genes=Array.from({length:100},(_,i)=>'GENE'+i);
const input={genes,matrix:genes.map((_,i)=>Array.from({length:8},(_,j)=>5+i*.13+Math.sin(i*4+j*1.3)+Math.cos(i*j*.3)+(i<20&&j>=4?2:0))),groups:[1,1,1,1,2,2,2,2],gamma:1};
async function post(path,body){const r=await fetch(origin+path,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)});assert.equal(r.status,200,path);return r.json()}
assert.equal((await fetch(origin+'/api/health')).status,200);
const html=await (await fetch(origin)).text();assert.ok(html.includes('A new direction'));assert.ok(html.includes('Ma&#x27;ayan Lab')||html.includes("Ma'ayan Lab"));
const asset=html.match(/src="([^\"]+\/_next\/[^\"]+)"/)||html.match(/src="(\/_next\/[^\"]+)"/);assert.ok(asset,'Client JS asset linked');assert.equal((await fetch(new URL(asset[1],origin))).status,200);
const cd=await post('/api/cd2',input),expected=cd2(input);for(let i=0;i<100;i++)assert.ok(Math.abs(cd.results[i].coefficient-expected.results[i].coefficient)<1e-10);
const enrichment={signature:cd.results,geneSets:[{term:'set A',genes:genes.slice(0,20)},{term:'set B',genes:genes.slice(30,60)}]};const pe=await post('/api/paea2',enrichment);const expectedPe=paea2(enrichment);assert.equal(pe.results.length,expectedPe.results.length);for(let i=0;i<pe.results.length;i++){const a=pe.results[i],b=expectedPe.results[i];assert.equal(a.term,b.term);assert.equal(a.overlap,b.overlap);assert.deepEqual(a.genes,b.genes);for(const key of ['score','angleDegrees','pValue','adjustedPValue'])assert.ok(Math.abs(a[key]-b[key])<1e-10,key)}
const list=await post('/mcp',{jsonrpc:'2.0',id:1,method:'tools/list'});assert.deepEqual(list.result.tools.map(t=>t.name),['cd2','paea2']);
for(const [name,args] of [['cd2',input],['paea2',enrichment]]){const result=await post('/mcp',{jsonrpc:'2.0',id:2,method:'tools/call',params:{name,arguments:args}});assert.ok(!result.result.isError);assert.ok(JSON.parse(result.result.content[0].text).results.length)}
assert.equal((await fetch(origin+'/api/cd2',{method:'POST',headers:{'Content-Type':'application/json'},body:'{}'})).status,400);
console.log('PASS: health, page, client asset, CD2/PAEA2 numerical results, MCP discovery/calls, invalid-input rejection at '+origin);
