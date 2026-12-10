import {readFile} from 'node:fs/promises';
import path from 'node:path';
import catalog from './library-catalog.json' with {type:'json'};
import {paea2,assert} from './analysis.mjs';
export {catalog};
const cache=new Map();
export async function loadLibrary(id){
 const library=catalog.find(l=>l.id===id);assert(library,'Unknown built-in library. Use GET /api/libraries to list available IDs.');
 if(!cache.has(id)){
  const text=await readFile(path.join(process.cwd(),'public','libraries',library.file),'utf8');
  const sets=text.split(/\r?\n/).filter(l=>l.trim()).map(line=>{const [term,,...genes]=line.split('\t');return {term,genes:genes.map(g=>g.trim()).filter(Boolean)}});
  assert(sets.length===library.sets,'Built-in library is incomplete.');cache.set(id,sets);
 }
 return {library,geneSets:cache.get(id)};
}
export async function runEnrichment(input){
 assert(input&&typeof input==='object','Provide an enrichment request.');
 if(input.libraryId!==undefined){
  assert(input.geneSets===undefined,'Choose either libraryId or geneSets, not both.');
  const {library,geneSets}=await loadLibrary(input.libraryId);
  return {...paea2({signature:input.signature,geneSets},{maxGeneSets:10000}),library:{id:library.id,label:library.label,sets:library.sets,sha256:library.sha256}};
 }
 return paea2(input);
}
