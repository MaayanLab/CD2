// Adapted from MaayanLab/geode, GPL-2.0. Original source: /source/geode.py.
export function assert(ok,message){if(!ok)throw new Error(message)}
const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
export function eigen(a){
 const n=a.length,v=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));a=a.map(r=>r.slice());
 for(let sweep=0;sweep<80;sweep++){let max=0;
 for(let p=0;p<n;p++)for(let q=p+1;q<n;q++){const apq=a[p][q];max=Math.max(max,Math.abs(apq));if(Math.abs(apq)<1e-12)continue;
 const t=Math.sign((a[q][q]-a[p][p])/(2*apq)||1)/(Math.abs((a[q][q]-a[p][p])/(2*apq))+Math.sqrt(1+((a[q][q]-a[p][p])/(2*apq))**2)),c=1/Math.sqrt(1+t*t),s=t*c;
 const app=a[p][p],aqq=a[q][q];a[p][p]=app-t*apq;a[q][q]=aqq+t*apq;a[p][q]=a[q][p]=0;
 for(let k=0;k<n;k++){if(k!==p&&k!==q){let x=a[k][p],y=a[k][q];a[k][p]=a[p][k]=c*x-s*y;a[k][q]=a[q][k]=s*x+c*y;}let x=v[k][p],y=v[k][q];v[k][p]=c*x-s*y;v[k][q]=s*x+c*y;}
 }if(max<1e-10)break;}
 return a.map((r,i)=>({value:r[i],vector:v.map(r=>r[i])})).sort((x,y)=>y.value-x.value);
}
export function cd2({genes,matrix,groups,gamma=1}){
 assert(Array.isArray(genes)&&genes.length>=3&&genes.length<=25000,'Provide 3–25,000 genes.');
 assert(genes.every(g=>typeof g==='string'&&g.trim())&&new Set(genes.map(g=>g.toUpperCase())).size===genes.length,'Gene identifiers must be nonempty and unique (case insensitive).');
 assert(Array.isArray(groups)&&groups.length>=4&&groups.length<=48&&groups.every(g=>[0,1,2].includes(g)),'Provide 4–48 sample labels: 0 exclude, 1 control, 2 perturbation.');
 assert(groups.filter(x=>x===1).length>=2&&groups.filter(x=>x===2).length>=2,'Use at least two samples per group.');
 assert(typeof gamma==='number'&&gamma>=0&&gamma<=1,'Gamma must be between 0 and 1.');
 assert(Array.isArray(matrix)&&matrix.length===genes.length&&matrix.every(r=>Array.isArray(r)&&r.length===groups.length&&r.every(Number.isFinite)),'Expression matrix must be finite numeric values, with one row per gene and one column per sample.');
 assert(genes.length*groups.length<=300000,'Matrix exceeds the hosted limit of 300,000 expression values. Use the Python or R package for larger datasets.');
 const ids=groups.map((g,i)=>g?i:-1).filter(i=>i>=0),labels=ids.map(i=>groups[i]),n=ids.length,p=genes.length;
 // Match scipy.stats.mstats.zscore(data) in upstream GeoDE: axis=0, ddof=0.
 const mu=ids.map(j=>mean(matrix.map(r=>r[j]))),sd=ids.map((j,k)=>Math.sqrt(mean(matrix.map(r=>(r[j]-mu[k])**2))));
 assert(sd.every(x=>x>1e-14),'Each included sample must have nonzero variance across genes.');
 const z=matrix.map(r=>ids.map((j,k)=>(r[j]-mu[k])/sd[k]));
 const diff=z.map(r=>mean(r.filter((_,j)=>labels[j]===2))-mean(r.filter((_,j)=>labels[j]===1)));
 const x=z.map(r=>{let m=mean(r);return r.map(v=>v-m)});
 const gram=Array.from({length:n},()=>Array(n).fill(0));
 for(const r of x)for(let i=0;i<n;i++)for(let j=i;j<n;j++)gram[i][j]+=r[i]*r[j];
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)gram[i][j]=gram[j][i];
 const eig=eigen(gram),total=eig.reduce((s,e)=>s+Math.max(0,e.value),0),keep=eig.filter(e=>e.value>1e-12&&e.value/total>0.001);
 assert(keep.length>0,'No variable components remain after standardization.');
 const sigma=mean(keep.map(e=>e.value/(n-2))),b=Array(p).fill(0);
 for(const e of keep){const v=x.map(r=>r.reduce((s,t,j)=>s+t*e.vector[j],0)/Math.sqrt(e.value));const w=v.reduce((s,t,j)=>s+t*diff[j],0)/(gamma*e.value/(n-2)+(1-gamma)*sigma);v.forEach((t,j)=>b[j]+=t*w)}
 const norm=Math.hypot(...b);assert(norm>1e-12,'The groups have no resolvable characteristic direction.');
 const results=genes.map((gene,i)=>({gene,coefficient:b[i]/norm,meanDifference:mean(ids.filter(j=>groups[j]===2).map(j=>matrix[i][j]))-mean(ids.filter(j=>groups[j]===1).map(j=>matrix[i][j]))})).sort((a,b)=>Math.abs(b.coefficient)-Math.abs(a.coefficient));
 return {method:'CD2',implementation:'GeoDE chdir port; axis=0 standardization; no gene-level significance test',genes:p,samples:n,components:keep.length,gamma,results};
}
export function paea2({signature,geneSets},{maxGeneSets=500}={}){
 assert(Array.isArray(signature)&&signature.length>=3&&signature.length<=25000,'Provide a complete signature with 3–25,000 genes.');
 assert(signature.every(r=>typeof r.gene==='string'&&r.gene.trim()&&Number.isFinite(r.coefficient)),'Signature requires gene and finite coefficient fields.');
 const names=signature.map(r=>r.gene.toUpperCase());assert(new Set(names).size===names.length,'Duplicate genes in signature.');
 assert(Array.isArray(geneSets)&&geneSets.length>0&&geneSets.length<=maxGeneSets,`Provide 1–${maxGeneSets} gene sets.`);
 assert(geneSets.every(s=>typeof s.term==='string'&&s.term.trim()&&Array.isArray(s.genes)&&s.genes.length<=25000&&s.genes.every(g=>typeof g==='string')),'Each gene set needs a term and gene array (at most 25,000 entries).');
 assert(new Set(geneSets.map(s=>s.term)).size===geneSets.length,'Gene set terms must be unique.');
 const norm=Math.hypot(...signature.map(r=>r.coefficient));assert(norm>0,'Signature cannot be zero.');const n=names.length;
 const positions=new Map(names.map((g,i)=>[g,i]));
 const results=geneSets.map(set=>{const members=new Set(set.genes.map(g=>g.split(',')[0].toUpperCase())),indices=Array.from(members).map(g=>positions.get(g)).filter(i=>i!==undefined).sort((a,b)=>a-b),overlap=indices.map(i=>names[i]),m=overlap.length;let score=0,pValue=1,angle=Math.PI/2;
 if(m>1&&m<n){score=Math.min(1,Math.sqrt(indices.reduce((s,i)=>s+(signature[i].coefficient/norm)**2,0)));angle=Math.acos(score);
 const constant=Math.log(2/Math.sqrt(2*Math.PI))+n/2*Math.log(n/(n-m))+m/2*Math.log((n-m)/m)+0.5*Math.log(m/(2*n)*(n-m));
 let sum=0;const step=angle/9999;
 for(let i=1;i<10000;i++){const t=i*step;if(t===0)continue;const density=Math.exp(constant+(n-m-1)*Math.log(Math.sin(t))+(m-1)*Math.log(Math.cos(t)));if(Number.isFinite(density))sum+=density*(i===9999?0.5:1)}pValue=Math.min(1,sum*step);
 }return {term:set.term,overlap:m,score,angleDegrees:angle*180/Math.PI,pValue,adjustedPValue:1,tested:m>1&&m<n,genes:overlap};}).sort((a,b)=>a.pValue-b.pValue);
 let q=1;for(let i=results.length-1;i>=0;i--){q=Math.min(q,results[i].pValue*results.length/(i+1));results[i].adjustedPValue=q}
 return {method:'PAEA2',implementation:'GeoDE principal angle and approximate null-density integration (10,000 points); BH correction across all supplied sets',results};
}
export const schemas={cd2:{type:'object',properties:{genes:{type:'array',items:{type:'string'}},matrix:{type:'array',items:{type:'array',items:{type:'number'}}},groups:{type:'array',items:{type:'integer',enum:[0,1,2]}},gamma:{type:'number',minimum:0,maximum:1,default:1}},required:['genes','matrix','groups'],additionalProperties:false},paea2:{type:'object',properties:{libraryId:{type:'string',description:'Built-in library ID from GET /api/libraries; use instead of geneSets.'},signature:{type:'array',items:{type:'object',properties:{gene:{type:'string'},coefficient:{type:'number'}},required:['gene','coefficient']}},geneSets:{type:'array',items:{type:'object',properties:{term:{type:'string'},genes:{type:'array',items:{type:'string'}}},required:['term','genes']}}},required:['signature'],oneOf:[{required:['libraryId']},{required:['geneSets']}],additionalProperties:false}};
export async function readBody(request){if(Number(request.headers.get('content-length'))>16000000)throw new Error('Request exceeds 16 MB.');const text=await request.text();assert(text.length<=16000000,'Request exceeds 16 MB.');return JSON.parse(text)}
