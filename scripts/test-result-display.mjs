import assert from 'node:assert/strict';
import {splitDirections,enrichmentDisplay} from '../lib/result-display.mjs';
const rows=[{gene:'a',coefficient:-.1},{gene:'b',coefficient:.2},{gene:'c',coefficient:-.8},{gene:'d',coefficient:0},{gene:'e',coefficient:.7}];
const before=JSON.stringify(rows),x=splitDirections(rows);
assert.deepEqual(x.up.map(r=>r.gene),['e','b']);assert.deepEqual(x.down.map(r=>r.gene),['c','a']);assert.equal(x.zero.length,1);assert.equal(JSON.stringify(rows),before);
assert.equal(splitDirections([]).up.length,0);assert.equal(splitDirections([{coefficient:1}]).down.length,0);
const e=enrichmentDisplay([{pValue:1},{pValue:.01},{pValue:0},{pValue:.001}]);assert.deepEqual(e.map(r=>r.barValue),[300,3,2,0]);
console.log('PASS independent up/down rankings, zero/empty handling, unmodified signature, sorted finite enrichment bars');
