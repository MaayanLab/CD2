'use client';
import Link from 'next/link';
import {useEffect,useState} from 'react';
import './notebook-tutorial.css';

import type {NotebookBlock,NotebookNavItem,NotebookOutput,NotebookPage} from '../../lib/notebook-tutorial';

const CODE_PREF='cd2-tutorial-show-code';

function CodeCell({block}:{block:Extract<NotebookBlock,{type:'code'}>}){
 const [copied,setCopied]=useState(false);
 async function copy(){try{await navigator.clipboard.writeText(block.source);setCopied(true);setTimeout(()=>setCopied(false),1500)}catch{/* clipboard unavailable */}}
 return <div className="nb-code">
  <div className="nb-code-bar"><span>PYTHON</span><button type="button" onClick={copy} aria-label="Copy code to clipboard">{copied?'Copied':'Copy'}</button></div>
  {/* Highlighted by Pygments at export time from the repository's own notebook. */}
  <pre><code dangerouslySetInnerHTML={{__html:block.html}}/></pre>
 </div>;
}

function Outputs({outputs}:{outputs:NotebookOutput[]}){
 if(!outputs.length)return null;
 return <div className="nb-outputs" aria-label="Output">
  {outputs.map((o,k)=>o.type==='text'?<pre key={k} className="nb-stream">{o.text}</pre>
   :o.type==='image'?<img key={k} src={o.src} alt={o.alt} loading="lazy"/>
   :<div key={k} className="nb-table" dangerouslySetInnerHTML={{__html:o.html}}/>)}
 </div>;
}

export default function NotebookTutorial({title,notebook,source,nav,page,basePath='/tutorial'}:{
 title:string;notebook:string;source:string;nav:NotebookNavItem[];page:NotebookPage;basePath?:string;
}){
 const [showCode,setShowCode]=useState(true);
 useEffect(()=>{try{if(localStorage.getItem(CODE_PREF)==='0')setShowCode(false)}catch{}},[]);
 function toggleCode(){const next=!showCode;setShowCode(next);try{localStorage.setItem(CODE_PREF,next?'1':'0')}catch{}}

 const index=nav.findIndex(p=>p.slug===page.slug);
 const prev=nav[index-1],next=nav[index+1];
 const href=(slug:string)=>`${basePath}/${slug}`;
 const groups:{group:string|null;items:NotebookNavItem[]}[]=[];
 for(const item of nav){const last=groups.at(-1);if(last&&item.group&&last.group===item.group)last.items.push(item);else groups.push({group:item.group,items:[item]})}

 return <div className={'nb-tutorial'+(showCode?'':' hide-code')}>
  <aside className="nb-sidebar" aria-label="Tutorial contents">
   <div className="nb-eyebrow"><span/> TUTORIAL</div>
   <p className="nb-sidebar-title">{title}</p>
   <nav>{groups.map((g,gi)=><div key={gi} className="nb-nav-group">
    {g.group&&<p className="nb-nav-label">{g.group}</p>}
    <ol>{g.items.map(item=>{const active=item.slug===page.slug;return <li key={item.slug}>
     <Link href={href(item.slug)} className={active?'active':undefined} aria-current={active?'page':undefined}>{item.title}</Link>
     {active&&page.outline.length>1&&<ul>{page.outline.filter(o=>o.level===3).map(o=><li key={o.id}><a href={'#'+o.id}>{o.title}</a></li>)}</ul>}
    </li>})}</ol>
   </div>)}</nav>
   <div className="nb-sidebar-links"><a href={notebook} download>Download notebook (.ipynb)</a><a href={source} target="_blank" rel="noreferrer">View on GitHub</a></div>
  </aside>

  <article className="nb-main">
   <div className="nb-toolbar">
    <div className="nb-eyebrow"><span/> {page.group?page.group.toUpperCase()+' · ':''}STEP {index+1} OF {nav.length}</div>
    <label className="nb-toggle"><input type="checkbox" checked={showCode} onChange={toggleCode}/> Show code</label>
   </div>
   <h2>{page.title}</h2><p className="help">This is a rendered notebook with saved outputs, not a live Python runtime. Figures are displayed in monochrome; the downloadable notebook preserves their original colors.</p>
   {page.blocks.map((b,k)=>b.type==='markdown'
    // Narrative HTML is rendered at export time from the repository's own notebook; no user input is inserted.
    ?<div key={k} className="nb-markdown" dangerouslySetInnerHTML={{__html:b.html}}/>
    :<section key={k} className="nb-cell"><CodeCell block={b}/><Outputs outputs={b.outputs}/></section>)}
   <nav className="nb-pager" aria-label="Tutorial pages">
    {prev?<Link href={href(prev.slug)} className="prev"><span>← PREVIOUS</span>{prev.title}</Link>:<span/>}
    {next?<Link href={href(next.slug)} className="next"><span>NEXT →</span>{next.title}</Link>:<span/>}
   </nav>
  </article>
 </div>;
}
