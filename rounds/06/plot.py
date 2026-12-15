"""Generate an adult tissue summary from E21 aggregate fragment contrasts."""
from csv import DictReader
from pathlib import Path
import sys
rows=list(DictReader(open(sys.argv[1]),delimiter='\t'))
data={(e['tissue'],e['gene']):e for e in rows if e['depth']=='complete' and e['evidence']=='any'}
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 510" width="960" height="510" role="img">',
     '<title>Adult mouse transcription at two neighboring genes</title>',
     '<desc>Changes for Nr0b1 and Gk are opposite in testis and proximal epididymis. Lines show sensitivity to omitting one mouse.</desc>',
     '<rect width="960" height="510" fill="#fcfbf8"/>',
     '<g font-family="DejaVu Sans,Arial,sans-serif" fill="#172f40">']
def label(x,y,t,size=15,bold=400,color='#172f40',anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{bold}" fill="{color}" text-anchor="{anchor}">{t}</text>')
def line(x1,y1,x2,y2,stroke,width=1):
    svg.append(f'<line x1="{x1}" x2="{x2}" y1="{y1}" y2="{y2}" stroke="{stroke}" stroke-width="{width}" stroke-linecap="round"/>')
def x(v):return 495+56*v
label(30,39,'Two neighboring genes change in opposite directions',27,700)
label(30,68,'Adult Dax-short mice   /   Carrier minus control in mean log₂(unique fragments per million + 1)',16)
label(30,115,'Tissue',14,700)
label(210,115,'Gene',14,700)
label(921,115,'Change',14,700,anchor='end')
for n in range(-3,6):
    label(x(n),115,str(n) if n<=0 else '+'+str(n),14,400,anchor='middle')
    line(x(n),125,x(n),411,'#52697a' if n==0 else '#d6dedd',2 if n==0 else 1)
for i,(t,tissue,n) in enumerate([('ep','Epididymal head','4 + 4'),('t','Testis','4 + 4'),('ad','Adrenal','3 + 4')]):
    a=151+96*i
    label(30,a+14,tissue,15,700)
    label(30,a+37,n+' mice',14,400,'#52697a')
    if i:line(30,a-26,928,a-26,'#cbd4d4')
    for j,(gene,color) in enumerate([('Nr0b1','#036b74'),('Gk','#a04321')]):
        y=a+j*40
        r=data[t,gene]
        mu,lo,hi=[float(r[k]) for k in ['delta','loo_min','loo_max']]
        assert min(mu,lo)>=-3.1 and max(mu,hi)<5.85
        label(210,y+6,gene,16,700,color)
        line(x(lo),y,x(hi),y,color,3)
        for v in [lo,hi]:line(x(v),y-6,x(v),y+6,color,2)
        svg.append(f'<circle cx="{x(mu)}" cy="{y}" r="6.5" fill="{color}" stroke="#fcfbf8" stroke-width="1.5"/>')
        label(921,y+6,f'{mu:+.2f}',16,700,color,anchor='end')
label(30,451,'Dots show the complete cohort. Lines span estimates after omitting each mouse in turn.',15,600)
label(30,479,'These ranges measure sensitivity to individual mice. The adrenal comparison includes one degraded control.',14,400,'#52697a')
svg.append('</g></svg>')
Path(sys.argv[2]).write_text('\n'.join(svg)+'\n')
