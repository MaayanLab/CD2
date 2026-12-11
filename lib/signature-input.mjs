// Parse weighted signatures independently of the expression-analysis workflow.
export function parseSignature(text){
 const lines=text.replace(/^\uFEFF/,'').trim().split(/\r?\n/).filter(line=>line.trim());
 if(!lines[0])throw Error('Upload or paste a weighted gene signature first.');
 const delimiter=lines[0].includes('\t')?'\t':',';
 function cells(line){
  const result=[];let value='',quoted=false;
  for(let i=0;i<line.length;i++){
   const c=line[i];
   if(c==='"'){if(quoted&&line[i+1]==='"'){value+='"';i++}else quoted=!quoted;}
   else if(c===delimiter&&!quoted){result.push(value.trim());value=''}else value+=c;
  }
  if(quoted)throw Error('Unclosed quote in signature. Use one gene per line.');
  result.push(value.trim());return result;
 }
 const rows=lines.map(cells),headers=rows[0].map(s=>s.toLowerCase());
 const genes=['gene','genes','symbol','gene_symbol','geneid'];
 const weights=['coefficient','weight','score','logfc','log2foldchange','stat'];
 let geneIndex=0,weightIndex=1,start=0;
 if(genes.includes(headers[0])||headers.some(h=>weights.includes(h))){
  geneIndex=headers.findIndex(h=>genes.includes(h));weightIndex=headers.findIndex(h=>weights.includes(h));start=1;
  if(geneIndex<0||weightIndex<0)throw Error('The header must include gene and coefficient (or weight, score, logFC, log2FoldChange, stat).');
 }
 const signature=rows.slice(start).map((row,i)=>{
  const gene=row[geneIndex],raw=row[weightIndex];
  if(!gene||!raw||!Number.isFinite(Number(raw)))throw Error(`Signature row ${i+start+1} needs a gene and a finite numeric weight.`);
  return {gene,coefficient:Number(raw)};
 });
 if(signature.length<3||signature.length>25000)throw Error('Provide a complete signature with 3–25,000 genes.');
 const names=signature.map(r=>r.gene.toUpperCase());
 if(new Set(names).size!==names.length)throw Error('Duplicate genes in signature. Use one row per gene.');
 if(!signature.some(r=>r.coefficient!==0))throw Error('Signature cannot contain only zero weights.');
 return signature;
}
