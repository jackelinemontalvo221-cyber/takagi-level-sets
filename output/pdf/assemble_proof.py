"""Build the Chinese research manuscript under output/pdf, from D: project root.

First run XeLaTeX with -output-directory=tmp/pdfs on takagi-proof.tex.
The pages use XeLaTeX for mathematics and Chinese typesetting, ReportLab
for the diagram and running furniture, and pypdf for PDF assembly.
"""
from pathlib import Path
from io import BytesIO
from math import atan2,cos,sin,pi
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader, PdfWriter

base = Path(__file__).resolve().parents[2]
original = base / "tmp/pdfs/takagi-proof.pdf"
dest = base / "output/pdf/高木函数的可数无穷水平集-证明稿.pdf"
ink,teal,soft,light,orange = map(HexColor, ("#152E40","#006F69","#506474","#C8DAD9","#B45129"))
reader=PdfReader(original)
writer=PdfWriter()
assert len(reader.pages)==10


def diagram(c,w,h,top):
    y=h-top
    def segment(a,b,tone=teal):
        x0,y0=a
        x1,y1=b
        c.setStrokeColor(tone)
        c.setFillColor(tone)
        c.setLineWidth(1.2)
        c.line(x0,y0,x1,y1)
        angle=atan2(y1-y0,x1-x0)
        p=c.beginPath()
        p.moveTo(x1,y1)
        for delta in (2.66,-2.66):
            p.lineTo(x1+5*cos(angle+delta),y1+5*sin(angle+delta))
        p.close()
        c.drawPath(p,fill=1,stroke=0)
    for j in range(4):
        x=92+100*j
        c.setFillColor(teal)
        c.circle(x,y,8.5,stroke=0,fill=1)
        c.setFillColorRGB(1,1,1)
        c.setFont('Helvetica-Bold',8.5)
        c.drawCentredString(x,y-3,'A')
        segment((x+9.7,y),(x+89,y))
        for k in range(2):
            dx=22+29*k
            segment((x+3+3*k,y-9),(x+dx-4,y-29),orange)
            c.setStrokeColor(orange)
            c.setLineWidth(1.1)
            c.setFillColorRGB(1,1,1)
            c.circle(x+dx,y-36,7,fill=1,stroke=1)
            c.setFont("Helvetica-Bold",8.5)
            c.setFillColor(orange)
            c.drawCentredString(x+dx,y-39,'B')
    c.setFillColor(teal)
    c.setFont("Helvetica-Bold",13)
    c.drawCentredString(502,y-2,'...')


for i,page in enumerate(reader.pages,1):
    width,height = float(page.mediabox.width),float(page.mediabox.height)
    packet=BytesIO()
    canvas=Canvas(packet,pagesize=(width,height))
    canvas.setLineWidth(.6)
    canvas.setStrokeColor(light)
    canvas.line(62,height-46,width-62,height-46)
    canvas.line(62,47,width-62,47)
    canvas.setFillColor(teal)
    canvas.rect(62,height-46.8,46,1.6,stroke=0,fill=1)
    canvas.setFont('Helvetica-Bold',8)
    canvas.drawString(62,height-38,'TAKAGI   /   LEVEL SETS')
    canvas.setFont('Helvetica',8)
    canvas.setFillColor(soft)
    canvas.drawRightString(width-62,height-38,'RESEARCH DRAFT     2026.12.12')
    canvas.setFont('Helvetica',8)
    canvas.drawString(62,32,'FRACTAL ANALYSIS     /     '+ ('OVERVIEW' if i==1 else
                       'BINARY PATHS' if i<=5 else 'DIMENSION' if i==6 else
                       'RATIONAL ORDINATES' if i<10 else 'EXAMPLE AND REFERENCES'))
    canvas.setFont('Helvetica-Bold',9)
    canvas.setFillColor(teal)
    canvas.drawRightString(width-62,32,f'{i:02d}   /   {len(reader.pages)}')
    if i==1:
        diagram(canvas,width,height,578)
    canvas.showPage()
    canvas.save()
    packet.seek(0)
    page.merge_page(PdfReader(packet).pages[0])
    writer.add_page(page)
labels=['两项定理','基本方程','三个短纵词','共用纵坐标小数','排除其他解','满维数','聚点数的二进编码','互素筛法','完整既约分母','算例和文献']
for i,t in enumerate(labels):
    writer.add_outline_item(t,i)
writer.add_metadata({'/Title':'高木函数的可数无穷水平集','/Subject':'高度集合的满维性与指定分母上的有理高度','/Author':'研究草稿'})
with dest.open('wb') as output:
    writer.write(output)
assert len(PdfReader(dest).pages)==10
print(dest,dest.stat().st_size)
