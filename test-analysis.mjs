import {cd2,paea2} from './lib/analysis.mjs';
import assert from 'node:assert/strict';
import fs from 'node:fs';
const genes=Array.from({length:100},(_,i)=>'GENE'+i),matrix=genes.map((_,i)=>Array.from({length:8},(_,j)=>5+i*.13+Math.sin(i*4+j*1.3)+Math.cos(i*j*.3)+(i<20&&j>=4?2:0))),groups=[1,1,1,1,2,2,2,2];
const geneSets=[{term:'set A',genes:genes.slice(0,20)},{term:'set B',genes:genes.slice(30,60)},{term:'no overlap',genes:['ABSENT']}];
const cases=[0,.5,1].map(gamma=>{const input={genes,matrix,groups,gamma};const cd=cd2(input);const pe=paea2({signature:cd.results,geneSets});assert.ok(Math.abs(cd.results.reduce((s,r)=>s+r.coefficient**2,0)-1)<1e-10);assert.equal(pe.results.find(r=>r.term==='no overlap').tested,false);return {input,cd,pe,geneSets}});
const orig=cases[2].cd,reverse=cd2({genes,matrix,groups:groups.map(g=>3-g)});for(const r of orig.results)assert.ok(Math.abs(r.coefficient+reverse.results.find(x=>x.gene===r.gene).coefficient)<1e-10);
assert.throws(()=>cd2({genes,matrix,groups:[1,2,2,2,2,2,2,2]}));assert.throws(()=>cd2({genes:['A','A','B'],matrix:[[1,2,3,4],[2,3,4,5],[3,4,5,6]],groups:[1,1,2,2]}));assert.throws(()=>paea2({signature:[{gene:'A',coefficient:NaN}],geneSets}));
fs.mkdirSync(new URL('./work/',import.meta.url),{recursive:true});fs.writeFileSync(new URL('./work/numerical-fixtures.json',import.meta.url),JSON.stringify(cases));console.log('PASS: normalization, direction reversal, degenerate and duplicate input validation.');
