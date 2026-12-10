import {readBody} from '../../../lib/analysis.mjs';
import {runEnrichment} from '../../../lib/libraries.mjs';
export async function POST(request:Request){try{return Response.json(await runEnrichment(await readBody(request)))}catch(e){return Response.json({error:(e as Error).message},{status:400})}}
