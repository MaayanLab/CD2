'use client';
import {useEffect,useId,useMemo,useRef} from 'react';
import {explorerMarkup,mountExplorer} from './gamma-runtime.mjs';
import './gamma-explorer.css';

export default function GammaExplorer({compact=false}:{compact?:boolean}){
 const ref=useRef<HTMLDivElement>(null);
 const id=useId().replace(/[^a-zA-Z0-9_-]/g,'');
 const prefix='gamma-'+id;
 const html=useMemo(()=>explorerMarkup.replaceAll('INSTANCE',prefix),[prefix]);
 useEffect(()=>{
  const root=ref.current;if(!root)return;
  // Reset generated variance controls on remount, including React Strict Mode.
  root.innerHTML=html;
  return mountExplorer(root,prefix);
 },[html,prefix]);
 // This is a fixed, repository-owned template; no uploaded data is inserted as HTML.
 return <div ref={ref} className={'gamma-explorer'+(compact?' compact':'')} aria-label={compact?'Interactive characteristic direction explorer':'Interactive gamma tutorial'} dangerouslySetInnerHTML={{__html:html}}/>;
}
