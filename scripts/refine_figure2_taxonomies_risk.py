#!/usr/bin/env python3
"""Typography and palette refinement of Figure 2; exact frozen memberships.

Creates a standalone A and an A+B composite, retaining all diagnostic dots
and numerical encodings from the approved vector Figure 2. No refitting.
"""
from pathlib import Path
import os, io, json, copy
_root=Path(__file__).resolve().parents[1]
_base=_root/'results'/'figure_builds'
os.environ.setdefault('FIG_BASE', str(_base))
import build_figures as src
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color
from pypdf import PdfReader, PdfWriter, Transformation
import pdfplumber, pypdfium2 as pdfium

BASE=Path(os.environ['FIG_BASE'])
OUT=BASE/'figures/Figure2'
VARIANT=os.environ.get('FIGURE2_VARIANT','')
if VARIANT: OUT=OUT/('test_'+VARIANT)
OUT.mkdir(parents=True,exist_ok=True)
W,H=900,650
NAVY='#283F78'; INDIGO='#4A4F91'; BERRY='#873E62'; PLUM='#726483'
ELN2024_COLOUR=os.environ.get('ELN2024_COLOUR','#795238')
audit={'source':'Frozen membership tables used for the three original alternatives',
       'typography':'Taxonomy labels 9.0 pt; risk labels 10.0 pt; MARCS 10.5 pt',
       'layout':'IPSS-M opposite IWG-PM, then ELN2022, then ELN2024; risk labels centered; no footer text',
       'variant':VARIANT or 'approved_warm_brown',
       'frameworks':{},'flows':[]}

def tint(col,white):
    c=HexColor(col)
    return Color(c.red*(1-white)+white,c.green*(1-white)+white,c.blue*(1-white)+white)

def box(cv,x,y,w,h,fill,border=None):
    cv.setFillColor(fill);cv.setStrokeColor(HexColor(border or '#FFFFFF'))
    cv.setLineWidth(.45);cv.rect(x,y,w,h,fill=1,stroke=bool(border))

def label(cv,text,x,y,size=9,align='left',bold=False,col='#20252D'):
    src.txt(cv,text,x,y,size,align,bold,col)

def heading(cv,title,subtitle,x,y,width,col):
    box(cv,x,y-4,width,26,tint(col,.94))
    box(cv,x,y-4,3,26,HexColor(col))
    label(cv,title,x+10,y+9,11.3,bold=True,col=col)
    if subtitle:label(cv,subtitle,x+10,y-1,8,col=col)

def stack(cv,d,order,x,top,height,side,col):
    ns=d.category.value_counts();gap=1.9;scale=(height-gap*(len(order)-1))/ns.sum()
    cursor=top;bars={};out=[]
    for i,cat in enumerate(order):
        h=ns[cat]*scale;lo=cursor-h;bars[cat]=(lo,cursor)
        # Risk gets a restrained ordered shade; taxonomy bins share one tone.
        white=(.18+.60*i/max(1,len(order)-1)) if side=='right' else .64
        box(cv,x,lo,9.5,h,tint(col,white),col)
        if side=='left':
            ly=top-i*height/max(1,len(order)-1)
            cv.setStrokeColor(tint(col,.45));cv.setLineWidth(.35)
            cv.line(x-1,(lo+cursor)/2,x-7,ly+2.7)
            name=src.shorten(cat)
            label(cv,f'{name} ({int(ns[cat]):,})',x-10,ly,9.0,'right')
        else:
            name=cat.split('_',1)[1].replace('-',' ')
            # Align by the actual geometric center, including small strata.
            ly=(lo+cursor)/2-10*.34
            label(cv,f'{name} ({int(ns[cat]):,})',x+17,ly,10.0,col=col)
        out.append({'category':cat,'n':int(ns[cat]),'center_y':(lo+cursor)/2,
                    'label_baseline_y':ly,'height':h})
        cursor=lo-gap
    return bars,out

def main_panel():
    path=OUT/('Figure2A_taxonomies_risk_refined'+('_'+VARIANT if VARIANT else '')+'.png')
    cv=canvas.Canvas(str(path.with_suffix('.pdf')),pagesize=(W,H))
    label(cv,'A',9,625,17,bold=True)
    label(cv,'Molecular classifications',132,626,12.3,'center',True)
    label(cv,'MARCS',470,626,14,'center',True)
    label(cv,'Risk stratifications',793,626,12.3,'center',True)
    nodes,sc=src.class_nodes(cv,344,250,581,552,7)
    left={k:v[0] for k,v in nodes.items()};right=left.copy()
    configs=[('IWG-PM',src.iwg,src.iwg_order,573,181,NAVY,'MDS molecular taxonomy'),
             ('Tazi',src.tazi,src.tazi_order,345,150,BERRY,'AML molecular taxonomy'),
             ('Kewan',src.kewan,src.kewan_order,151,123,PLUM,'MDS / secondary AML clusters')]
    for name,d,order,top,height,col,sub in configs:
        heading(cv,f'{name}   (n={len(d):,})',sub,12,top+13,212,col)
        bars,meta=stack(cv,d,order,224,top,height,'left',col)
        audit['frameworks'][name]={'n':len(d),'bars':meta,'colour':col}
        for cat in order:
            lo,hi=bars[cat];b=d[d.category==cat].groupby('class').size();off=0
            for k in src.classes:
                n=int(b.get(k,0))
                if not n:continue
                a=lo+off/b.sum()*(hi-lo);z=lo+(off+n)/b.sum()*(hi-lo);cy=left[k]
                src.ribbon(cv,(233.5,a),(344,cy),(344,cy+n*sc),(233.5,z),src.pal[k],alpha=.30)
                left[k]+=n*sc;off+=n
                audit['flows'].append({'framework':name,'category':cat,'class':k,'n':n})
    configs=[('IPSS-M',['IPSSM_Very-High','IPSSM_High','IPSSM_Moderate-High','IPSSM_Moderate-Low','IPSSM_Low','IPSSM_Very-Low'],573,181,INDIGO,'MDS risk'),
             ('ELN2022',['ELN2022_adverse','ELN2022_intermediate','ELN2022_favorable'],345,150,BERRY,'AML risk · intensive'),
             ('ELN2024',['ELN2024_adverse','ELN2024_intermediate','ELN2024_favorable'],151,123,ELN2024_COLOUR,'AML risk · less intensive')]
    for name,order,top,height,col,sub in configs:
        d=src.risk[src.risk.framework==name]
        heading(cv,name,sub,718,top+13,171,col)
        bars,meta=stack(cv,d,order,718,top,height,'right',col)
        audit['frameworks'][name]={'n':len(d),'bars':meta,'colour':col}
        for cat in order:
            lo,hi=bars[cat];b=d[d.category==cat].groupby('class').size();off=0
            for k in src.classes:
                n=int(b.get(k,0))
                if not n:continue
                a=lo+off/b.sum()*(hi-lo);z=lo+(off+n)/b.sum()*(hi-lo);cy=right[k]
                src.ribbon(cv,(594,cy),(718,a),(718,z),(594,cy+n*sc),src.pal[k],alpha=.30)
                right[k]+=n*sc;off+=n
                audit['flows'].append({'framework':name,'category':cat,'class':k,'n':n})
    for k,(lo,hi) in nodes.items():
        src.rect(cv,344,lo,250,hi-lo,src.pal[k],.23)
        name=src.disp[k]
        name={'ASXL1-dominant dysplastic':'ASXL1-dominant\ndysplastic',
              'SF3B1-dominant low-blast MDS':'SF3B1-dominant\nlow-blast MDS',
              'TET2-dominant low-blast':'TET2-dominant\nlow-blast'}.get(name,name)
        lines=len(name.split('\n'));size=10.5
        y=(lo+hi)/2-size*.33+(lines-1)*size*.54
        label(cv,name,354,y,size)
        assert left[k]<=hi+1e-6 and right[k]<=hi+1e-6,(k,left[k],right[k],hi)
    cv.save()
    for name,d,order in src.taxes:
        assert sum(x['n'] for x in audit['flows'] if x['framework']==name)==len(d)
    assert sum(x['n'] for x in audit['flows'] if x['framework'] in ['ELN2022','ELN2024','IPSS-M'])==7140
    return path.with_suffix('.pdf')

def combined(apath):
    # Reuse the approved diagnostic dotplots as vectors, including all counts,
    # legends and the exact MARCS palette. Group the three schemes as panel B.
    source=_root/'data/figure_inputs/figure2_diagnostic_source.pdf'
    if not source.exists():source=BASE/'figures/main/Figure2.pdf'
    with pdfplumber.open(source) as doc:
        p=doc.pages[0];w,h=p.width,p.height
        letters={v: [c for c in p.chars if c['text']==v and c['size']>10] for v in 'BCD'}
        # Panel letters precede the diagnostic heading row in the lower panel.
        hits=[c for c in letters['B'] if c['top']>h*.35]
        b=max(hits,key=lambda c:c['top'])
        top=h-b['top']+5
        regions=[]
        for v in 'BCD':
            hh=min(letters[v],key=lambda c:abs(c['top']-b['top']))
            regions.append((hh['x0']-1,h-hh['bottom']-1,hh['x1']+1,h-hh['top']+1))
    original=PdfWriter(clone_from=source).pages[0]
    # No class is outlined: the dark casing of the light fusion-enriched AML swatches in the frozen
    # diagnostic panels is redrawn in the swatch fill colour (#E9D8A6).
    cs=original.get_contents()
    cs.set_data(cs.get_data().replace(b'.431373 .368627 .207843 RG',b'.913725 .847059 .650980 RG'))
    original.replace_contents(cs)
    original.cropbox.lower_left=(0,0);original.cropbox.upper_right=(w,top)
    factor=W/w;bh=top*factor
    writer=PdfWriter();page=writer.add_blank_page(width=W,height=H+bh+10)
    page.merge_transformed_page(original,Transformation().scale(factor),over=True)
    # White out only the old panel letters; leave diagnostic plot primitives intact.
    overlay=io.BytesIO();cv=canvas.Canvas(overlay,pagesize=(W,H+bh+10))
    for x0,y0,x1,y1 in regions:
        cv.setFillColor(HexColor('#FFFFFF'));cv.rect(x0*factor,y0*factor,(x1-x0)*factor,(y1-y0)*factor,fill=1,stroke=0)
    label(cv,'B',9,bh-20,17,bold=True)
    cv.save();overlay.seek(0);page.merge_page(PdfReader(overlay).pages[0])
    page.merge_transformed_page(PdfReader(apath).pages[0],Transformation().translate(0,bh+10),over=True)
    path=OUT/('Figure2_AB_taxonomies_risk_diagnoses_refined'+('_'+VARIANT if VARIANT else '')+'.pdf')
    with path.open('wb') as f:writer.write(f)
    audit['diagnostic_source']=str(source)
    audit['diagnostic_crop_height_points']=top
    audit['diagnostic_change']='Original B/C/D grouped as B; diagnostic dots, labels and legend unchanged'
    return path

def render(path,dpi):
    doc=pdfium.PdfDocument(path);page=doc[0]
    im=page.render(scale=dpi/72).to_pil().convert('RGB')
    im.save(path.with_suffix('.png'),dpi=(dpi,dpi))
    preview=im.copy();preview.thumbnail((1500,2400));preview.save(OUT/(path.stem+'_preview.png'))
    page.close();doc.close()

if __name__=='__main__':
    a=main_panel();b=combined(a)
    for p in [a,b]:render(p,400)
    # Display-aligned count table, keeping the diagnostic source values exact.
    import pandas as pd
    records=[{'panel':'A','subpanel':r['framework'],'metric':'flow_n',
              'label':r['category']+' -> '+src.disp[r['class']], 'value':r['n']}
             for r in audit['flows']]
    records += [{'panel':'A','subpanel':'MARCS','metric':'class_n',
                 'label':src.disp[k],'value':int(src.counts[k])} for k in src.classes]
    ns=_root/'data/figure_inputs/figure2_diagnostic_numbers_source.csv'
    if ns.exists():
        d=pd.read_csv(ns);d=d[d.panel.isin(['B','C','D'])].copy()
        for _,r in d.iterrows():
            lab=str(r['group']) if pd.notna(r['group']) else ''
            for old in sorted(src.disp,key=len,reverse=True):lab=lab.replace(old,src.disp[old])
            records.append({'panel':'B','subpanel':{'B':'WHO 2016','C':'WHO 2022','D':'ICC 2022'}[r.panel],
                            'metric':r['item'],'label':lab,'value':r.value})
        audit['diagnostic_numeric_rows_preserved']=len(d)
    pd.DataFrame(records).to_csv(OUT/'Figure2_source.csv',index=False)
    (OUT/'Figure2_refinement_provenance.json').write_text(json.dumps(audit,indent=2))
    print(a);print(b)
