import {redirect} from 'next/navigation';
import {tutorialNav} from '../../lib/notebook-tutorial';

export default function TutorialIndex(){redirect(`/tutorial/${tutorialNav[0].slug}`)}
