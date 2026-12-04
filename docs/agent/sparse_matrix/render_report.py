"""Render the five-page editable Markdown report with vector figures.

Requirements are isolated from the standard-library-only semantic prototype.
Refuses to accept a report with != 5 pages or out-of-page text. Use --preview
for five PNGs in a temporary directory; do not commit these intermediate files.
"""
import argparse
import html
from pathlib import Path
import re
import reportlab
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, PageBreak,
                               Table, TableStyle, Flowable, Preformatted, KeepTogether)
import fitz

HERE=Path(__file__).resolve().parent
BASE='https://github.com/SakshamDiwan/DistributedPanGA/blob/f3423551b5d222072a102f5cacad583e0a33e74a/'
SOURCES={
    'C1':BASE+'src/extract.c#L85', 'C2':BASE+'src/dsort.c#L546',
    'C3':BASE+'src/kmer_adapter.c#L6', 'C4':BASE+'src/fastga_pipeline.c#L237',
    'C5':BASE+'src/pga-mpi-merge.c#L822', 'C6':BASE+'src/fastga_pipeline.c#L1483',
    'C7':BASE+'src/task_plan.c#L82',
    'C8':BASE+'src/run_cmd.c',
    'C10':BASE+'src/fastga_pipeline.c#L881',
    'C9':'https://github.com/SakshamDiwan/DistributedPanGA/blob/37014f1/docs/agent/r3-extract-sort-report.md',
    '1':'https://doi.org/10.1093/bioadv/vbaf238',
    '2':'https://arxiv.org/abs/2010.10055',
}
INK=colors.HexColor('#18334B'); TEAL=colors.HexColor('#087F8C')
PALE=colors.HexColor('#EDF5F6'); GRAY=colors.HexColor('#54616E')
W,H=612,792; MARGIN=43; WIDTH=W-2*MARGIN


def fonts():
    local=Path('/usr/share/fonts/truetype')
    bundled=Path(reportlab.__file__).parent/'fonts'
    for name,system,fallback in [('Body','LiberationSans-Regular.ttf','Vera.ttf'),
                                  ('Body-Bold','LiberationSans-Bold.ttf','VeraBd.ttf'),
                                  ('Body-Italic','LiberationSans-Italic.ttf','VeraIt.ttf'),
                                  ('Mono','LiberationMono-Regular.ttf','VeraMono.ttf')]:
        file=local/system
        if not file.exists(): file=bundled/fallback
        pdfmetrics.registerFont(TTFont(name,str(file)))
    pdfmetrics.registerFontFamily('Body',normal='Body',bold='Body-Bold',italic='Body-Italic',boldItalic='Body-Bold')


def inline(text):
    text=html.escape(text)
    code=[]
    def protect(match):
        code.append(match.group(1))
        return f'@@CODE{len(code)-1}@@'
    text=re.sub(r'`([^`]+)`',protect,text)
    text=re.sub(r'\*\*(.*?)\*\*',r'<b>\1</b>',text)
    text=re.sub(r'(?<![\w*])\*(?!\s)([^*\n]+?)(?<!\s)\*(?![\w*])',r'<i>\1</i>',text)
    for i,part in enumerate(code):
        text=text.replace(f'@@CODE{i}@@','<font name="Mono" size="8.5">'+part+'</font>')
    def cite(match):
        items=match.group(1).split(',')
        if not all(i in SOURCES or i=='H1' for i in items): return match.group(0)
        return '<font color="#087F8C" size="8">['+', '.join(
            f'<link href="{SOURCES[i]}">{i}</link>' if i in SOURCES else i for i in items)+']</font>'
    return re.sub(r'\[([^\]]+)\]',cite,text)


class Pipeline(Flowable):
    def __init__(self):
        super().__init__(); self.width=WIDTH; self.height=151
    def draw(self):
        c=self.canv; boxw=(WIDTH-28)/3; boxh=57
        boxes=[(0,87,'1  EXTRACT','Whole contigs -> rank','(12,8) syncmers; 40-mers'),
               (boxw+14,87,'2  SORT + LCP','8 / 12-base ranges -> rank','Histogram / MPI / radix / seam'),
               (2*(boxw+14),87,'3  COUNT + FILL','Complete 12-base groups','Task counts / resident seed window'),
               (2*(boxw+14),10,'4  DYNAMIC QUEUE','Cost batches / giant windows','Claim / MPI_Get from all producers'),
               (boxw+14,10,'5  CHAIN + ALIGN','Fetched item / shared genome','Strand split / sort / window extend'),
               (0,10,'6  CLEANUP + OUTPUT','Giant reunification / PAF union','.las -> .1aln -> ALNtoPAF')]
        for x,y,title,line1,line2 in boxes:
            c.setFillColor(PALE);c.setStrokeColor(colors.HexColor('#B5D5D9'))
            c.roundRect(x,y,boxw,boxh,4,fill=1,stroke=1)
            c.setFillColor(INK);c.setFont('Body-Bold',9);c.drawString(x+8,y+39,title)
            c.setFont('Body',8.2);c.drawString(x+8,y+24,line1)
            c.setFillColor(GRAY);c.setFont('Body',7.6);c.drawString(x+8,y+11,line2)
        c.setStrokeColor(TEAL);c.setFillColor(TEAL);c.setLineWidth(1.2)
        def arrow(x1,y1,x2,y2):
            c.line(x1,y1,x2,y2)
            p=c.beginPath();p.moveTo(x2,y2)
            if x1==x2:p.lineTo(x2-3,y2+5);p.lineTo(x2+3,y2+5)
            elif x2>x1:p.lineTo(x2-4,y2-3);p.lineTo(x2-4,y2+3)
            else:p.lineTo(x2+4,y2-3);p.lineTo(x2+4,y2+3)
            p.close();c.drawPath(p,fill=1,stroke=0)
        arrow(boxw+2,115,boxw+12,115)
        arrow(2*boxw+16,115,2*boxw+26,115)
        arrow(2*(boxw+14)+boxw/2,85,2*(boxw+14)+boxw/2,69)
        arrow(2*(boxw+14)-2,38,2*boxw+16,38)
        arrow(boxw+12,38,boxw+2,38)


class Matrices(Flowable):
    def __init__(self):super().__init__();self.width=WIDTH;self.height=94
    def draw(self):
        c=self.canv
        def matrix(x,label,rows,cols):
            c.setFont('Body-Bold',11);c.setFillColor(INK);c.drawString(x,77,label)
            left=x+33;top=66;cellw=22;rowh=18
            c.setFont('Mono',10)
            for i,row in enumerate(rows):
                for j,value in enumerate(row):
                    c.setFillColor(TEAL if value else GRAY)
                    c.drawCentredString(left+cellw*j,top-rowh*i,str(value))
            c.setStrokeColor(INK);c.setLineWidth(.7)
            c.line(left-14,top+10,left-14,top-2*rowh-3)
            c.line(left+cellw*(cols-1)+14,top+10,left+cellw*(cols-1)+14,top-2*rowh-3)
        matrix(6,'L =',[[13,0],[13,0],[0,12]],2)
        matrix(155,'R =',[[1,1],[1,1],[0,1]],2)
        matrix(319,'S =',[[13,13,0],[13,13,0],[12,12,12]],3)
        c.setFillColor(GRAY);c.setFont('Body',8)
        c.drawString(6,3,'Rows: x0, x1, x2.  S includes diagonal; emit its four nonzero off-diagonal entries.')


def footer(canvas,doc):
    canvas.saveState()
    canvas.setStrokeColor(TEAL);canvas.setLineWidth(.8);canvas.line(MARGIN,H-30,W-MARGIN,H-30)
    canvas.setFont('Body',7.5);canvas.setFillColor(GRAY)
    canvas.drawString(MARGIN,25,'DistributedPanGA  |  Research foundations  |  main f342355')
    canvas.drawRightString(W-MARGIN,25,f'{doc.page} / 5')
    canvas.restoreState()


def render(source,dest):
    fonts()
    body=ParagraphStyle('body',fontName='Body',fontSize=9.8,leading=12.3,textColor=INK,
                        spaceAfter=6.2,allowWidows=0,allowOrphans=0)
    title=ParagraphStyle('title',parent=body,fontName='Body-Bold',fontSize=21,leading=24,spaceAfter=8)
    heading=ParagraphStyle('heading',parent=body,fontName='Body-Bold',fontSize=11.4,leading=14,
                           spaceBefore=5,spaceAfter=4,keepWithNext=True)
    smallhead=ParagraphStyle('smallhead',parent=heading,fontSize=10,leading=12)
    tablebody=ParagraphStyle('table',parent=body,fontSize=8.9,leading=10.9,spaceAfter=0)
    mono=ParagraphStyle('code',fontName='Mono',fontSize=8.1,leading=10.8,textColor=INK,
                        backColor=PALE,borderPadding=6,spaceAfter=8,spaceBefore=3)
    story=[]
    pages=source.read_text().split('<!-- PAGE -->')
    if len(pages)!=5: raise ValueError('editable source must declare exactly five pages')
    for page,section in enumerate(pages):
        if page:story.append(PageBreak())
        lines=section.strip().splitlines();i=0
        while i<len(lines):
            line=lines[i].strip()
            if not line:i+=1;continue
            if line.startswith('# '):story.append(Paragraph(inline(line[2:]),title));i+=1
            elif line.startswith('### '):story.append(Paragraph(inline(line[4:]),smallhead));i+=1
            elif line.startswith('## '):story.append(Paragraph(inline(line[3:]),heading));i+=1
            elif line==':::pipeline':story.append(Pipeline());i+=1
            elif line==':::matrix':story.append(Matrices());i+=1
            elif line.startswith('```'):
                code=[];i+=1
                while i<len(lines) and not lines[i].startswith('```'):code.append(lines[i]);i+=1
                story.append(Preformatted('\n'.join(code),mono));i+=1
            elif line.startswith('|'):
                rows=[]
                while i<len(lines) and lines[i].strip().startswith('|'):
                    cells=[c.strip() for c in lines[i].strip().strip('|').split('|')]
                    if not all(re.fullmatch(r'[-: ]+',c) for c in cells):
                        rows.append([Paragraph(inline(c),tablebody) for c in cells])
                    i+=1
                ratio={0:.24,1:.24,3:.48,4:.28}.get(page,.3)
                table=Table(rows,colWidths=[WIDTH*ratio,WIDTH*(1-ratio)],hAlign='LEFT')
                table.setStyle(TableStyle([
                    ('BACKGROUND',(0,0),(-1,0),PALE),('VALIGN',(0,0),(-1,-1),'TOP'),
                    ('LINEBELOW',(0,0),(-1,0),.7,TEAL),
                    ('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#CBD6DE')),
                    ('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),
                    ('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),4)]))
                story.extend([table,Spacer(1,7)])
            elif re.match(r'^(- |\d\. )',line):
                content=re.sub(r'^(- |\d\. )','',line)
                bullet='\u2022' if line.startswith('-') else line[:2]
                style=ParagraphStyle('bullet',parent=body,leftIndent=12,firstLineIndent=0,
                                     bulletIndent=0,spaceAfter=4)
                story.append(Paragraph(inline(content),style,bulletText=bullet));i+=1
            else:
                paragraph=[line];i+=1
                while i<len(lines) and lines[i].strip():paragraph.append(lines[i].strip());i+=1
                story.append(Paragraph(inline(' '.join(paragraph)),body))
    doc=SimpleDocTemplate(str(dest),pagesize=(W,H),rightMargin=MARGIN,leftMargin=MARGIN,
                          topMargin=43,bottomMargin=42,title='Adaptive seeds as a sparse relation',
                          author='DistributedPanGA research',pageCompression=1)
    doc.build(story,onFirstPage=footer,onLaterPages=footer)
    pdf=fitz.open(dest)
    if len(pdf)!=5:raise ValueError(f'report has {len(pdf)} pages; expected exactly five')
    for i,page in enumerate(pdf):
        for b in page.get_text('dict')['blocks']:
            if 'lines' not in b:continue
            for line in b['lines']:
                for span in line['spans']:
                    x0,y0,x1,y1=span['bbox']
                    if x0<25 or x1>W-25 or y0<15 or y1>H-12:
                        raise ValueError(f'out-of-page text on {i+1}: {span["text"]}')
        print(f'Page {i+1}: {len(page.get_text().split())} extracted words')
    print(f'PASS: exactly {len(pdf)} pages; text bounds checked; {dest.stat().st_size} bytes')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=HERE.parent/'sparse-matrix-foundations.md')
    p.add_argument('--output',type=Path,default=HERE.parent/'sparse-matrix-foundations.pdf')
    p.add_argument('--preview',type=Path)
    args=p.parse_args();render(args.source,args.output)
    if args.preview:
        args.preview.mkdir(parents=True,exist_ok=True)
        for i,page in enumerate(fitz.open(args.output)):
            page.get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(args.preview/f'page-{i+1}.png')


if __name__=='__main__':main()
