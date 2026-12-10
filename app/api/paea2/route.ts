import {paea2,readBody} from '../../../lib/analysis.mjs';
export async function POST(request:Request){try{return Response.json(paea2(await readBody(request)))}catch(e){return Response.json({error:(e as Error).message},{status:400})}}
