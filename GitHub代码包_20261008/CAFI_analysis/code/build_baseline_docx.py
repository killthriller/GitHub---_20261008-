"""Export the original Table 1 chapter's recalculated CSV to a readable Word table."""
from pathlib import Path
import csv
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

root=Path(__file__).resolve().parents[1]
assert (root/'code/data_helpers.R').is_file()
document=Document()
section=document.sections[0]
section.orientation=WD_ORIENT.LANDSCAPE
section.page_width=Inches(11.7);section.page_height=Inches(8.3)
section.top_margin=section.bottom_margin=Inches(.5)
section.left_margin=section.right_margin=Inches(.6)
for name in ('Normal','Title','Heading 1'):
    style=document.styles[name];style.font.name='Times New Roman';style.font.color.rgb=RGBColor(0,0,0)
    style.font.size=Pt(10 if name=='Normal' else 16)
    style.paragraph_format.space_after=Pt(5)
    style.paragraph_format.space_before=Pt(0)
    fonts=style.element.get_or_add_rPr().find(qn('w:rFonts'))
    if fonts is not None:
        for key in list(fonts.attrib):
            if 'Theme' in key: del fonts.attrib[key]
        for key in ('ascii','hAnsi','eastAsia','cs'):fonts.set(qn('w:'+key),'Times New Roman')
# Bundled document defaults may contain a coloured paragraph rule; this table uses no title rule.
for element in (document.styles.element,document.element):
    for rule in list(element.iter(qn('w:pBdr'))):rule.getparent().remove(rule)

def border(cell, edge, width='8'):
    props=cell._tc.get_or_add_tcPr()
    borders=props.find(qn('w:tcBorders'))
    if borders is None:borders=OxmlElement('w:tcBorders');props.append(borders)
    rule=OxmlElement('w:'+edge);rule.set(qn('w:val'),'single');rule.set(qn('w:sz'),width);rule.set(qn('w:color'),'000000');borders.append(rule)

def build_table(filename,title,subtitle):
    document.add_paragraph(title,'Title')
    p=document.add_paragraph(subtitle)
    p.paragraph_format.space_after=Pt(5)
    with (root/'results/tables'/filename).open(newline='') as stream:
        records=list(csv.reader(stream))
    table=document.add_table(rows=1,cols=len(records[0]));table.autofit=False
    widths=([3.0]+[1.7]*(len(records[0])-1)) if len(records[0])>2 else [3.8,2.5]
    for j,width in enumerate(widths):table.columns[j].width=Inches(width)
    for i,record in enumerate(records):
        row=table.rows[0] if i==0 else table.add_row()
        row._tr.get_or_add_trPr().append(OxmlElement('w:cantSplit'))
        if i==0:row._tr.get_or_add_trPr().append(OxmlElement('w:tblHeader'))
        for j,value in enumerate(record):
            cell=row.cells[j];cell.width=Inches(widths[j])
            p=cell.paragraphs[0];p.paragraph_format.space_after=Pt(1);p.paragraph_format.space_before=Pt(1)
            p.paragraph_format.line_spacing=1
            p.alignment=WD_ALIGN_PARAGRAPH.LEFT if j==0 else WD_ALIGN_PARAGRAPH.CENTER
            run=p.add_run(value);run.font.name='Times New Roman';run.font.size=Pt(10)
            run.bold=i==0 or (j==0 and value and not value.startswith('  '))
            if i==0:border(cell,'top','12');border(cell,'bottom','8')
            if i==len(records)-1:border(cell,'bottom','12')
    p=document.add_paragraph('Values are mean (SD) or n (%). Categorical percentages use non-missing responses; missing counts are shown separately. CAFI uses the original cohort-specific item catalogue. Education uses original cohort definitions; HRS GED is in the lower category. Mortality and landmark sample sizes are reported separately.')
    p.paragraph_format.space_before=Pt(5)
    for run in p.runs:run.font.size=Pt(9)

build_table('Table1_Baseline_Characteristics.csv','Baseline characteristics of the four mortality study cohorts',
            'Table 1  Participants eligible at the designated baseline wave')
document.add_page_break()
build_table('TableS_ELSA_Descriptive.csv','ELSA descriptive baseline characteristics',
            'Supplementary table  ELSA is not included in mortality evaluation')
document.core_properties.title='Baseline characteristics of the revised original project'
document.core_properties.subject='Recalculated baseline characteristics'
document.save(root/'results/tables/Table1_Baseline_Characteristics.docx')
print('Created revised Table 1 and ELSA descriptive appendix from this run\'s CSV tables.')
