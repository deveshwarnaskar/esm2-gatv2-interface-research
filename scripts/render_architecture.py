"""PURPOSE: Render the canonical architecture as a readable, reproducible PDF.
BIOLOGICAL MEANING: Distinguish a working protein model from an untested hypothesis.
INPUT: ARCHITECTURE.md UTF-8 text. OUTPUT: One paginated PDF under output/pdf.
SHAPES: No model tensors; rows and paragraphs retain their source ordering.
MATH: This renderer does not calculate model results or modify experiment values.
PREREQUISITES: Markdown, ReportLab flowables, XML escaping, document typography.
SOURCES: https://docs.reportlab.com/reportlab/userguide/ ; model references are
preserved from ARCHITECTURE.md, the single scientific specification.
"""
from pathlib import Path
import re
import textwrap
from xml.sax.saxutils import escape
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, PageBreak,
                               Preformatted, Table, TableStyle, KeepTogether)

ROOT = Path(__file__).resolve().parents[1]
FONT_SETS = [
    (Path('C:/Windows/Fonts'), ('arial.ttf', 'arialbd.ttf', 'consola.ttf')),
    (Path('/usr/share/fonts/truetype/dejavu'),
     ('DejaVuSans.ttf', 'DejaVuSans-Bold.ttf', 'DejaVuSansMono.ttf')),
]
font_root, filenames = next(
    ((root, files) for root, files in FONT_SETS
     if all((root / name).exists() for name in files)),
    (None, None),
)
if font_root is None:
    raise FileNotFoundError('Arial or DejaVu fonts required for architecture PDF')
for name, filename in zip(('Body', 'BodyBold', 'Mono'), filenames):
    pdfmetrics.registerFont(TTFont(name, str(font_root / filename)))
pdfmetrics.registerFontFamily('Body', normal='Body', bold='BodyBold', italic='Body', boldItalic='BodyBold')
styles = getSampleStyleSheet()
styles.add(ParagraphStyle('Text', fontName='Body', fontSize=9.5, leading=14,
                         spaceAfter=7, textColor=colors.HexColor('#253044')))
styles.add(ParagraphStyle('Chapter', parent=styles['Text'], fontName='BodyBold',
                         fontSize=17, leading=22, spaceBefore=18, spaceAfter=12,
                         textColor=colors.HexColor('#12384e'), keepWithNext=True))
styles.add(ParagraphStyle('Sub', parent=styles['Text'], fontName='BodyBold',
                         fontSize=11.5, leading=16, spaceBefore=12, keepWithNext=True))
styles.add(ParagraphStyle('Cell', parent=styles['Text'], fontSize=8, leading=11, spaceAfter=0))
styles.add(ParagraphStyle('CodeBlock', fontName='Mono', fontSize=7.6, leading=10,
                         leftIndent=8, spaceBefore=5, spaceAfter=9,
                         textColor=colors.HexColor('#173f57')))


def inline(text):
    text = text.replace('\u2011', '-').replace('\u2013', '-').replace('\u2014', '-')
    text = escape(text)
    text = re.sub(r'\[([^\]]+)\]\((https?://[^)]+)\)', r'<link href="\2" color="#126e88">\1</link>', text)
    text = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', r'\1 (\2)', text)
    text = re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', text)
    text = re.sub(r'`([^`]+)`', r'<font name="Mono" size="8">\1</font>', text)
    return text


def footer(canvas, doc):
    canvas.saveState()
    canvas.setStrokeColor(colors.HexColor('#d2dde4'))
    canvas.line(45, 39, A4[0]-45, 39)
    canvas.setFont('Body', 8)
    canvas.setFillColor(colors.HexColor('#607487'))
    canvas.drawString(45, 26, 'CIGAT-ESM2 | Research implementation and evidence | 29 September 2026')
    canvas.drawRightString(A4[0]-45, 26, str(doc.page))
    canvas.restoreState()


def build():
    output = ROOT/'output/pdf/CIGAT_ESM2_COMPLETE_ARCHITECTURE_AND_MVP.pdf'
    output.parent.mkdir(parents=True, exist_ok=True)
    story = [Spacer(1, 65), Paragraph('CIGAT-ESM2', ParagraphStyle('Cover', parent=styles['Chapter'], fontSize=36, leading=43)),
             Paragraph('Complete architecture<br/>and non-de-novo MVP', styles['Chapter']), Spacer(1, 22),
             Paragraph('A beginner-readable technical specification, executable code map, actual experiments and the boundary of the proposed contribution.', styles['Text']),
             Spacer(1, 25), Paragraph('Evidence before claims', styles['Sub']),
             Paragraph('The internal graph intervention works as software. The first real pilot showed no detectable improvement. A larger leakage-controlled cohort is frozen, and validation-only geometry diagnosis is underway. Counterfactual geometry training remains a proposed research stage.', styles['Text']),
             Spacer(1, 25), Paragraph('Canonical source: ARCHITECTURE.md<br/>Continuation: frozen PINDER cohort and Stage A-C diagnosis, 29 September 2026<br/>Repository: deveshwarnaskar/esm2-gatv2-interface-research', styles['Text']), PageBreak()]
    lines = (ROOT/'ARCHITECTURE.md').read_text(encoding='utf-8').splitlines()
    headings = [l[3:] for l in lines if l.startswith('## ')]
    story.append(Paragraph('Reading map', styles['Chapter']))
    story.append(Paragraph('Start with sections 4-6 for the mechanism; section 23 gives the code-reading order. Sections 28-29 contain the implemented code, negative results, frozen diagnosis cohort, and validation-only continuation gate. Sections 14-20 describe the later, unimplemented de novo pipeline.', styles['Text']))
    for h in headings:
        story.append(Paragraph(inline(h), styles['Text']))
    story.append(PageBreak())
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line or line == '---' or line.startswith('# '):
            i += 1; continue
        if line.startswith('```'):
            block = []; i += 1
            while i < len(lines) and not lines[i].strip().startswith('```'):
                block.extend(textwrap.wrap(lines[i], width=94, replace_whitespace=False,
                                           drop_whitespace=False) or [''])
                i += 1
            # Small chunks permit page breaks in long directory trees/code examples.
            for start in range(0, len(block), 35):
                story.append(Preformatted('\n'.join(block[start:start+35]), styles['CodeBlock']))
            i += 1; continue
        if line.startswith('|'):
            rows = []
            while i < len(lines) and lines[i].strip().startswith('|'):
                row = [x.strip() for x in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r'[:\- ]+', x) for x in row):
                    rows.append(row)
                i += 1
            width = max(len(r) for r in rows)
            cells = [[Paragraph(inline(x), styles['Cell']) for x in r+['']*(width-len(r))] for r in rows]
            table = Table(cells, colWidths=[(A4[0]-90)/width]*width, repeatRows=1, hAlign='LEFT')
            table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dcecf0')),
                ('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),7),
                ('RIGHTPADDING',(0,0),(-1,-1),7),('TOPPADDING',(0,0),(-1,-1),7),
                ('BOTTOMPADDING',(0,0),(-1,-1),7),('LINEBELOW',(0,0),(-1,-1),.3,colors.HexColor('#dce3e8'))]))
            story.extend([table, Spacer(1,10)]); continue
        if line.startswith('## '):
            story.append(Paragraph(inline(line[3:]), styles['Chapter'])); i += 1; continue
        if line.startswith('### '):
            if line.startswith(('### 29.9 ', '### 29.11 ')):
                story.append(PageBreak())
            story.append(Paragraph(inline(line[4:]), styles['Sub'])); i += 1; continue
        if line.startswith('- ') or re.match(r'^\d+\. ', line):
            item = [line]; i += 1
            while (i < len(lines) and lines[i].strip()
                   and not lines[i].strip().startswith(('#','```','|','- ','>'))
                   and not re.match(r'^\d+\. ', lines[i].strip())):
                item.append(lines[i].strip()); i += 1
            story.append(Paragraph(inline(' '.join(item)), styles['Text']))
            continue
        paragraph = [line.lstrip('> ')]; i += 1
        while (i < len(lines) and lines[i].strip()
               and not lines[i].strip().startswith(('#','```','|','- ','>'))
               and not re.match(r'^\d+\. ', lines[i].strip())):
            paragraph.append(lines[i].strip()); i += 1
        story.append(Paragraph(inline(' '.join(paragraph)), styles['Text']))
    SimpleDocTemplate(str(output), pagesize=A4, rightMargin=45,leftMargin=45,
                      topMargin=45,bottomMargin=52, title='CIGAT-ESM2 Complete Architecture and MVP',
                      author='CIGAT-ESM2 research project').build(story,onFirstPage=footer,onLaterPages=footer)
    print(output)


if __name__ == '__main__':
    build()
