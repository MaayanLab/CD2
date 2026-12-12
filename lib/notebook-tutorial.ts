/** Types and helpers for the notebook tutorial data written by tutorial/export_web_tutorial.py. */
import data from './cd-tutorial.json';

export type NotebookOutput=
 |{type:'text';text:string}
 |{type:'html';html:string}
 |{type:'image';src:string;alt:string};
export type NotebookBlock=
 |{type:'markdown';html:string}
 |{type:'code';source:string;html:string;outputs:NotebookOutput[]};
export type NotebookPage={slug:string;title:string;group:string|null;outline:{id:string;title:string;level:number}[];blocks:NotebookBlock[]};
export type NotebookTutorialData={title:string;notebook:string;source:string;pages:NotebookPage[]};
export type NotebookNavItem=Pick<NotebookPage,'slug'|'title'|'group'>;

export const tutorial=data as NotebookTutorialData;

/** Page titles only, so the browser receives the full body of the current page alone. */
export const tutorialNav:NotebookNavItem[]=tutorial.pages.map(({slug,title,group})=>({slug,title,group}));

export function tutorialPage(slug:string){return tutorial.pages.find(p=>p.slug===slug)}
