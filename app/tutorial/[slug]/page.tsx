import type {Metadata} from 'next';
import {notFound} from 'next/navigation';
import NotebookTutorial from '../../../components/tutorial/NotebookTutorial';
import {tutorial,tutorialNav,tutorialPage} from '../../../lib/notebook-tutorial';

type Props={params:Promise<{slug:string}>};

export const dynamicParams=false;
export function generateStaticParams(){return tutorialNav.map(({slug})=>({slug}))}

export async function generateMetadata({params}:Props):Promise<Metadata>{
 const page=tutorialPage((await params).slug);
 return {title:page?`${page.title} · CD2 tutorial`:'CD2 tutorial'};
}

export default async function TutorialPage({params}:Props){
 const page=tutorialPage((await params).slug);
 if(!page)notFound();
 return <NotebookTutorial title={tutorial.title} notebook={tutorial.notebook} source={tutorial.source} nav={tutorialNav} page={page} basePath="/tutorial"/>;
}
