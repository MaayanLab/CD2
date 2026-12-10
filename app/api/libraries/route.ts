import catalog from '../../../lib/library-catalog.json';
export function GET(){return Response.json({libraries:catalog});}
