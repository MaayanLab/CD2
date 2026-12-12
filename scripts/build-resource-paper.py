"""Build the resource manuscript in the previously supplied Ma'ayan Lab report layout."""
from pathlib import Path
import json,html,re
from reportlab.platypus import BaseDocTemplate,PageTemplate,Frame,Paragraph,Spacer,Table,TableStyle,Image,FrameBreak,PageBreak,NextPageTemplate
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
ROOT=Path(__file__).resolve().parent.parent
D=json.loads((ROOT/'scripts/paper-content.json').read_text())
O=ROOT/'public/paper';O.mkdir(exist_ok=True)
A=ROOT/'scripts/paper-assets'
for name,file in [('Source','SourceSans3-Regular.ttf'),('SourceBold','SourceSans3-Bold.ttf'),('SourceItalic','SourceSans3-It.ttf')]:pdfmetrics.registerFont(TTFont(name,str(A/file)))
pdfmetrics.registerFontFamily('Source',normal='Source',bold='SourceBold',italic='SourceItalic',boldItalic='SourceBold')
BLUE=colors.HexColor('#1b65b9');NAVY=colors.HexColor('#08064b')
styles={
 'body':ParagraphStyle('body',fontName='Source',fontSize=10.4,leading=13.1,spaceAfter=8),
 'section':ParagraphStyle('section',fontName='SourceBold',fontSize=12,leading=15,textColor=colors.white,backColor=BLUE,borderPadding=(2,3,2,3),spaceBefore=9,spaceAfter=8,keepWithNext=True),
 'title':ParagraphStyle('title',fontName='SourceBold',fontSize=20,leading=23.5,textColor=NAVY,spaceAfter=12),
 'meta':ParagraphStyle('meta',fontName='Source',fontSize=10,leading=12.5,textColor=NAVY,spaceAfter=8),
 'abstract':ParagraphStyle('abstract',fontName='Source',fontSize=10.5,leading=13.1),
 'small':ParagraphStyle('small',fontName='Source',fontSize=8.5,leading=10.8,spaceAfter=6),
 'caption':ParagraphStyle('caption',fontName='Source',fontSize=10,leading=12.7,spaceAfter=10),
 'cell':ParagraphStyle('cell',fontName='Source',fontSize=10,leading=12.5),
}
def text(s):
 s=s.replace('–','-').replace('—','-').replace('‑','-')
 s=html.escape(s)
 return re.sub(r'(https://[^\s]+)',lambda m:'<link href="'+m[1].rstrip('.')+'" color="#1b65b9">'+m[1]+'</link>',s)
def p(s,style='body'):return Paragraph(text(s),styles[style])
PW,PH=595.276,841.89;LM=48;FW=PW-2*LM;GAP=16;CW=(FW-GAP)/2
header=Table([[Image(str(A/'maayan-lab-logo.png'),72,72),p('https://maayanlab.cloud','meta')]],colWidths=[FW-165,165]);header.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'MIDDLE'),('LEFTPADDING',(0,0),(-1,-1),0),('RIGHTPADDING',(0,0),(-1,-1),0)]))
front=[header,Spacer(1,12),p(D['title'],'title'),p(D['subtitle'],'meta'),p(D['status'],'meta')]
box=Table([[Paragraph('<b>Abstract</b><br/>'+text(D['abstract']),styles['abstract'])]],colWidths=[FW]);box.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,-1),colors.HexColor('#eeeeee')),('BOX',(0,0),(-1,-1),.5,BLUE),('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6)]));front.append(box)
height=sum(f.wrap(FW,PH)[1]+f.getSpaceBefore()+f.getSpaceAfter() for f in front)+8
bodytop=PH-48-height-22
assert bodytop>145
first=[Frame(LM,PH-48-height,FW,height,id='front',leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0),Frame(LM,48,CW,bodytop-48,id='left',leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0),Frame(LM+CW+GAP,48,CW,bodytop-48,id='right',leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)]
cols=[Frame(LM,48,CW,PH-96,id='left',leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0),Frame(LM+CW+GAP,48,CW,PH-96,id='right',leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)]
full=Frame(LM,48,FW,PH-96,id='full',leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)
def footer(c,doc):
 c.setFont('Source',8);c.setFillColor(colors.black);c.drawString(LM,28,'CD2 + PAEA2 | Resource manuscript draft | 11 December 2026');c.drawRightString(PW-LM,28,str(doc.page))
doc=BaseDocTemplate(str(O/'cd2-resource-paper.pdf'),pagesize=(PW,PH),title=D['title'],author='Maayan Lab resource draft; authorship pending confirmation')
doc.addPageTemplates([PageTemplate(id='First',frames=first,onPage=footer,autoNextPageTemplate='Two'),PageTemplate(id='Two',frames=cols,onPage=footer),PageTemplate(id='Full',frames=[full],onPage=footer)])
story=front+[FrameBreak(),NextPageTemplate('Two')]
for i,sec in enumerate(D['sections'],1):
 story.append(p(f'{i}. '+sec['title'],'section'))
 for para in sec['paragraphs']:story.append(p(para))
story.append(p('References','section'))
for i,ref in enumerate(D['references'],1):story.append(p(f'[{i}] '+ref,'small'))
story.extend([NextPageTemplate('Full'),PageBreak(),p('Table 1. Differential-expression method taxonomy','section'),p('The categories describe model geometry and use of joint-gene information. They are not performance rankings. Methods with different data requirements or experimental questions are not interchangeable.','caption')])
rows=[[p(t,'cell') for t in ['Category','Examples','Interpretation']]]+[[p(t,'cell') for t in row] for row in D['classification']]
table=Table(rows,colWidths=[115,130,FW-245],repeatRows=1,hAlign='LEFT');table.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),1,BLUE),('LINEBELOW',(0,1),(-1,-1),.35,colors.black),('TOPPADDING',(0,0),(-1,-1),8),('BOTTOMPADDING',(0,0),(-1,-1),8)]));story.append(table)
figs=json.loads((ROOT/'lib/benchmark-figures.json').read_text())
chosen=[figs[0],figs[1],figs[3]]
for i,f in enumerate(chosen,1):
 story.extend([PageBreak(),p(f'Figure {i}. '+f['title'],'section')])
 image=Image(str(ROOT/'public/benchmarks'/f['file']));scale=min(FW/image.imageWidth,540/image.imageHeight);image.drawWidth=image.imageWidth*scale;image.drawHeight=image.imageHeight*scale;story.append(image);story.append(Spacer(1,14));story.append(p(f['legend'],'caption'));story.append(p('Reproduced from the source benchmark report at revision cb40c0ed76dafe0abdf1a68b2254c76cf44d3124. Original source colors are preserved in this PDF. No experimental data were regenerated for this figure.','small'))
doc.build(story)
md=['# '+D['title'],D['subtitle'],D['status'],'## Abstract',D['abstract']]
for sec in D['sections']:md+=['## '+sec['title']]+sec['paragraphs']
md+=['## Table 1. Differential-expression method taxonomy','| Category | Examples | Interpretation |','|---|---|---|']+['| '+' | '.join(row)+' |' for row in D['classification']]
md+=['## Figures']
for i,f in enumerate(chosen,1):md+=[f'### Figure {i}. '+f['title'],f'![{f["alt"]}](https://cd2.k8s.maayanlab.cloud/benchmarks/{f["file"]})',f['legend']]
md+=['## References']+[f'{i}. {ref}' for i,ref in enumerate(D['references'],1)]
(O/'cd2-resource-paper.md').write_text('\n\n'.join(md)+'\n')
print('Built',O/'cd2-resource-paper.pdf')
