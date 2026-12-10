// Presentation helpers: never modify the full signature sent to enrichment.
export function splitDirections(rows){
 const ranked=[...rows].sort((a,b)=>Math.abs(b.coefficient)-Math.abs(a.coefficient));
 return {up:ranked.filter(r=>r.coefficient>0),down:ranked.filter(r=>r.coefficient<0),zero:ranked.filter(r=>r.coefficient===0)};
}
export function enrichmentDisplay(rows){
 return [...rows].sort((a,b)=>a.pValue-b.pValue).map(r=>({...r,barValue:Math.max(0,-Math.log10(Math.max(r.pValue,1e-300)))}));
}
