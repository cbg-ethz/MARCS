#!/usr/bin/env python3
"""Figure builders from frozen memberships and estimates (no synthetic observations).
Run after scripts/export_figure_inputs.R. `python3 scripts/build_figures.py` rebuilds Supplementary Figure S17.
"""
from pathlib import Path
import os
import csv, io, re, json, shutil, math
import pandas as pd
import pdfplumber, pypdfium2 as pdfium
from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfgen import canvas
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.lib.colors import HexColor, Color
from PIL import Image, ImageDraw

ROOT=Path(__file__).resolve().parents[1]; BASE=Path(os.environ.get("FIG_BASE", ROOT/"results/figure_builds"))
F=BASE/'figures'; IN=ROOT/'data/figure_inputs'
A=ROOT/'analyses/taxonomy_comparison'
C=pd.read_csv(IN/'classes.csv'); classes=C['class'].tolist()
disp=dict(zip(C['class'],C.display)); pal=dict(zip(C['class'],C.colour)); counts=dict(zip(C['class'],C.n))
inverse={v:k for k,v in disp.items()}
# display labels stored in the comparison data files
inverse.update({'TET2-dominant low-blast':'low-blast myelodysplastic/CMML-like','ASXL1-dominant dysplastic':'U2AF1/ASXL1 dysplastic','SF3B1-dominant low-blast MDS':'SF3B1-dominant low-blast MDS'})
def canonical(x): return inverse.get(x,x)
iwg=pd.read_csv(IN/'iwg.csv')
tazi=pd.read_csv(A/'data/tazi_marcs_assignments.csv').rename(columns={'MARCS':'class','tazi16':'category'})
kewan=pd.read_csv(A/'data/kewan_marcs_assignments.csv').rename(columns={'MARCS':'class','MC':'category'})
tazi['class']=tazi['class'].map(canonical); kewan['class']=kewan['class'].map(canonical)
kewan['category']=kewan['category'].map(lambda x:'MC-'+str(int(str(x).replace('MC-',''))))
risk=pd.read_csv(IN/'risk.csv')
assert len(iwg)==2279 and len(tazi)==3542 and len(kewan)==1357
for d in [iwg,tazi,kewan]: assert set(d['class'])<=set(classes) and not d.ID.duplicated().any()
iwg_order=['TP53-complex','AML-like','DDX41','der(1;7)','-7/SETBP1','EZH2-ASXL1','IDH-STAG2','BCOR/L1','U2AF1-157','U2AF1-34','del(5q)','mNOS','CCUS-like','No-event','bi-TET2','SRSF2','ZRSR2','SF3B1']
tazi_order=list(tazi.groupby('category')['class'].apply(lambda x:sum(classes.index(i) for i in x)/len(x)).sort_values().index)
kewan_order=['MC-'+str(i) for i in range(1,15)]
taxes=[('IWG-PM',iwg,iwg_order),('Tazi',tazi,tazi_order),('Kewan',kewan,kewan_order)]
for name,d,order in taxes:
    q=d.groupby(['category','class'],sort=False).size().rename('n').reset_index()
    q['framework']=name;q.to_csv(IN/(name+'_flows.csv'),index=False)

def txt(cv,s,x,y,size=8,align='left',bold=False,col='#222222',angle=0):
    cv.saveState();cv.translate(x,y);cv.rotate(angle);cv.setFillColor(HexColor(col));cv.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    for i,line in enumerate(s.split('\n')):
        chunks=re.split(r'(\b(?:SRSF2-dominant|TP53|NPM1|SRSF2|ASXL1|TET2|SF3B1|STAG2|DNMT3A|CEBPA|U2AF1|DDX41|WT1|IDH1|IDH2|BCORL1|BCOR|KMT2A|EZH2|ZRSR2)\b)',line)
        parts=[(part,('Helvetica-BoldOblique' if bold else 'Helvetica-Oblique') if j%2 else ('Helvetica-Bold' if bold else 'Helvetica')) for j,part in enumerate(chunks) if part]
        total=sum(stringWidth(part,font,size) for part,font in parts);xx=-total/2 if align=='center' else -total if align=='right' else 0
        for part,font in parts:cv.setFont(font,size);cv.drawString(xx,-i*size*1.08,part);xx+=stringWidth(part,font,size)
    cv.restoreState()

def rect(cv,x,y,w,h,col,alpha=.26):
    cv.saveState();cv.setFillColor(HexColor(col));cv.setFillAlpha(alpha);cv.setStrokeColor(HexColor(col));cv.setLineWidth(.35);cv.rect(x,y,w,h,fill=1,stroke=1);cv.restoreState()

def ribbon(cv,p0,p1,p2,p3,col,vertical=False,alpha=.32):
    cv.saveState();cv.setFillColor(HexColor(col));cv.setFillAlpha(alpha);p=cv.beginPath();p.moveTo(*p0)
    if vertical:
        dy=-38 if p0[1]>p1[1] else 38
        p.curveTo(p0[0],p0[1]+dy,p1[0]-65,p1[1],*p1);p.lineTo(*p2)
        p.curveTo(p2[0]-65,p2[1],p3[0],p3[1]+dy,*p3)
    else:
        mid=(p0[0]+p1[0])/2
        p.curveTo(mid,p0[1],mid,p1[1],*p1);p.lineTo(*p2);p.curveTo(mid,p2[1],mid,p3[1],*p3)
    p.close();cv.drawPath(p,fill=1,stroke=0);cv.restoreState()

def class_nodes(cv,x,w,top,height,gap=5):
    scale=(height-gap*8)/7180;cur=top;out={}
    for k in classes:
        h=counts[k]*scale;out[k]=(cur-h,cur);cur-=h+gap
    return out,scale

def draw_class_nodes(cv,nodes,x,w):
    short={'SF3B1-dominant low-blast MDS':'SF3B1-dominant\nlow-blast MDS','TET2-dominant low-blast':'TET2-dominant low-blast','ASXL1-dominant dysplastic':'ASXL1-dominant dysplastic'}
    for k,(lo,hi) in nodes.items():
        rect(cv,x,lo,w,hi-lo,pal[k],.23)
        s=short.get(disp[k],disp[k]);lines=len(s.split('\n'));size=7.4 if w>175 else 6.8
        txt(cv,s,x+5,(lo+hi)/2-size*.32+(lines-1)*size*.55,size)

def shorten(s):
    return {'s-AML1 (1 s-AML gene)':'s-AML1','s-AML2 (>=2 s-AML genes)':'s-AML2','s-AML2 (≥2 s-AML genes)':'s-AML2','CEBPA (biallelic)':'CEBPA bi','KMT2A rearrangement':'KMT2A-r','No events':'No events'}.get(s,s.replace(' rearrangement','-r'))

def taxonomy_arm(cv,d,order,kind,nodes,targetcur,scale,x=130,y=355,span=260):
    ns=d.category.value_counts(); n=sum(ns);gap=2
    extent=span-gap*(len(order)-1);cursor=0
    for idx,cat in enumerate(order):
        size=ns[cat]/n*extent
        block=d[d.category==cat].groupby('class').size();off=0
        if kind=='left': lo=y-cursor-size;hi=y-cursor
        else: lo=x+cursor;hi=lo+size
        for k in classes:
            v=block.get(k,0)
            if not v:continue
            a=off/ns[cat]*size;b=(off+v)/ns[cat]*size;cy=targetcur[k]
            if kind=='left':p0=(x+8,lo+a);p3=(x+8,lo+b)
            else:p0=(lo+a,y);p3=(lo+b,y)
            ribbon(cv,p0,(470,cy),(470,cy+v*scale),p3,pal[k],kind!='left')
            targetcur[k]+=v*scale;off+=v
        if kind=='left':
            rect(cv,x,lo,8,size,'#66717C',.32)
            labely=y-idx*span/(len(order)-1)
            cv.setStrokeColor(HexColor('#999999'));cv.setLineWidth(.3);cv.line(x-3,(lo+hi)/2,x-8,labely+2)
            txt(cv,f'{cat} ({ns[cat]})',x-11,labely,6.8,'right')
        else:
            rect(cv,lo,y if kind=='top' else y-7,size,7,'#66717C',.32)
            labelx=x+idx*span/(len(order)-1)
            cv.setStrokeColor(HexColor('#999999'));cv.setLineWidth(.3)
            cv.line((lo+hi)/2,y+(8 if kind=='top' else -8),labelx,y+(16 if kind=='top' else -16))
            txt(cv,shorten(cat),labelx,y+(21 if kind=='top' else -23),6.9,'left' if kind=='top' else 'right',angle=55)
        cursor+=size+gap

def panel2():
    path=F/'alternatives_Figure2A/Figure2A_option2_taxonomies_clover.pdf';cv=canvas.Canvas(str(path),pagesize=(680,430))
    txt(cv,'A',5,412,13,bold=True);txt(cv,'One framework across MDS and AML',340,412,10,'center',True)
    nodes,sc=class_nodes(cv,470,203,356,270,4);cur={k:v[0] for k,v in nodes.items()}
    taxonomy_arm(cv,iwg,iwg_order,'left',nodes,cur,sc,x=130,y=356,span=270)
    taxonomy_arm(cv,tazi,tazi_order,'top',nodes,cur,sc,x=175,y=300,span=255)
    taxonomy_arm(cv,kewan,kewan_order,'bottom',nodes,cur,sc,x=175,y=114,span=255)
    draw_class_nodes(cv,nodes,470,203)
    txt(cv,'IWG-PM molecular taxonomy',15,387,8.2,bold=True);txt(cv,'16 named + 2 residual groups; n=2,279',15,375,7)
    txt(cv,'Tazi AML taxonomy',300,395,8.2,'center',True)
    txt(cv,'16 classes; 15 represented, n=3,542',300,383,7,'center')
    txt(cv,'MARCS',570,378,10,'center',True);txt(cv,'9 classes; n=7,180',570,365,7.5,'center')
    txt(cv,'Kewan MDS / secondary AML clusters',300,25,8.2,'center',True)
    txt(cv,'14 predicted memberships; n=1,357',300,14,7,'center')
    txt(cv,'Descriptive crosswalks; source arms scaled separately. Two patients lack IWG-PM taxonomy labels.',5,2,6.3)
    cv.save();return path

def vertical_stack(cv,d,order,x,top,height,labelside,colour='#66717C',labelsize=6.6):
    ns=d.category.value_counts();extent=height-1.6*(len(order)-1);cursor=top;out={}
    for i,cat in enumerate(order):
        h=ns[cat]/sum(ns)*extent;lo=cursor-h;out[cat]=(lo,cursor);rect(cv,x,lo,7,h,colour,.30)
        ly=top-i*height/max(1,len(order)-1)
        cv.setStrokeColor(HexColor('#999999'));cv.setLineWidth(.25)
        anchor=x-5 if labelside=='left' else x+12
        cv.line(x if labelside=='left' else x+7,(lo+cursor)/2,anchor,ly+2)
        name=shorten(cat)
        if '_' in name:name=name.split('_',1)[1].replace('-',' ')
        txt(cv,f'{name} ({ns[cat]})',anchor-2 if labelside=='left' else anchor+2,ly,labelsize,'right' if labelside=='left' else 'left')
        cursor=lo-1.6
    return out

def panel3():
    path=F/'alternatives_Figure2A/Figure2A_option3_taxonomies_MARCS_risk.pdf';cv=canvas.Canvas(str(path),pagesize=(760,610))
    txt(cv,'A',5,591,13,bold=True);txt(cv,'Molecular classifications',90,592,9,'center',True);txt(cv,'MARCS',380,592,10,'center',True);txt(cv,'Risk stratifications',660,592,9,'center',True)
    nodes,sc=class_nodes(cv,300,192,555,505,7);left={k:v[0] for k,v in nodes.items()};right={k:v[0] for k,v in nodes.items()}
    for (name,d,order),top,height in zip(taxes,[550,350,170],[161,145,126]):
        txt(cv,f'{name}  (n={len(d):,})',82,top+14,8,'center',True)
        bars=vertical_stack(cv,d,order,180,top,height,'left')
        for cat in order:
            lo,hi=bars[cat];b=d[d.category==cat].groupby('class').size();off=0
            for k in classes:
                v=b.get(k,0)
                if not v:continue
                n=b.sum();a=lo+off/n*(hi-lo);z=lo+(off+v)/n*(hi-lo);cy=left[k]
                ribbon(cv,(187,a),(300,cy),(300,cy+v*sc),(187,z),pal[k],alpha=.34);left[k]+=v*sc;off+=v
    for name,order,top,height in [('ELN2022',['ELN2022_adverse','ELN2022_intermediate','ELN2022_favorable'],550,122),('ELN2024',['ELN2024_adverse','ELN2024_intermediate','ELN2024_favorable'],359,105),('IPSS-M',['IPSSM_Very-High','IPSSM_High','IPSSM_Moderate-High','IPSSM_Moderate-Low','IPSSM_Low','IPSSM_Very-Low'],200,146)]:
        d=risk[risk.framework==name];txt(cv,name+(' less intensive' if name=='ELN2024' else ''),666,top+15,8,'center',True)
        bars=vertical_stack(cv,d,order,625,top,height,'right',labelsize=7)
        for cat in order:
            lo,hi=bars[cat];b=d[d.category==cat].groupby('class').size();off=0
            for k in classes:
                v=b.get(k,0)
                if not v:continue
                n=b.sum();a=lo+off/n*(hi-lo);z=lo+(off+v)/n*(hi-lo);cy=right[k]
                ribbon(cv,(492,cy),(625,a),(625,z),(492,cy+v*sc),pal[k],alpha=.34);right[k]+=v*sc;off+=v
    draw_class_nodes(cv,nodes,300,192)
    txt(cv,'Same patients linked by frozen class; frameworks are crosswalks, not successive diagnostic steps.',5,22,7)
    txt(cv,'Source and target frameworks scaled separately. Risk annotations: n=7,140; taxonomy annotations: n=7,178.',5,10,7)
    cv.save();return path

def render(path,dpi=300,tiff=False):
    doc=pdfium.PdfDocument(path);p=doc[0];im=p.render(scale=dpi/72).to_pil().convert('RGB');im.save(path.with_suffix('.png'),dpi=(dpi,dpi))
    if tiff:im.save(path.with_suffix('.tiff'),compression='tiff_lzw',dpi=(dpi,dpi))
    p.close();doc.close()

def forest():
    rows=[('IWG-PM taxonomy','MDS, IWG-PM cohort; n=2,239','iwgpm/I4_paired_differences.csv','IWG-PM cohort','IWG-PM'),
      ('Tazi taxonomy','All ELN2022-scored AML; n=3,096','tazi/T4_paired_differences.csv','ELN2022-scored','Tazi'),
      ('Tazi taxonomy','MARCS + WHO genetic labels; n=3,096','tazi_alternatives/R4_variant_paired_differences.csv','ELN2022-scored','Tazi'),
      ('Tazi taxonomy','Blast-defined AML; n=1,556','tazi_blast_defined/S4_paired_differences.csv','blast-defined','Tazi'),
      ('Tazi taxonomy','AML, myelodysplasia-related; n=844','tazi_blast_defined/S4_paired_differences.csv','myelodysplasia-related','Tazi'),
      ('Kewan clusters','WHO 2022 MDS; n=1,104','kewan/K4_paired_differences.csv','WHO 2022 MDS (n=1104)','Kewan MC (14)')]
    path=F/'main/Figure3.pdf';cv=canvas.Canvas(str(path),pagesize=(680,408));source=[]
    txt(cv,'Paired prognostic comparisons on the same patients',340,390,11,'center',True)
    txt(cv,'A  Concordance difference',344,369,9,'center',True);txt(cv,'B  Five-year Brier difference',567,369,9,'center',True)
    regions={'C':(260,437,-.045,.045),'Brier':(490,650,-.022,.022)}
    for metric,(x0,x1,lo,hi) in regions.items():
        for v in ([-.04,-.02,0,.02,.04] if metric=='C' else [-.02,-.01,0,.01,.02]):
            x=x0+(v-lo)/(hi-lo)*(x1-x0);cv.setStrokeColor(HexColor('#dddddd' if v else '#888888'));cv.setLineWidth(.35 if v else .65);cv.line(x,66,x,350)
            txt(cv,f'{v:+.2f}' if metric=='C' else f'{v:+.3f}',x,53,6.7,'center')
    for i,(title,label,f,pop,comp) in enumerate(rows):
        y=332-i*46
        if i%2==0:cv.setFillColor(HexColor('#F4F5F6'));cv.rect(0,y-22,680,44,fill=1,stroke=0)
        txt(cv,title,7,y+6,8.5,bold=True);txt(cv,label,7,y-7,7.5)
        d=pd.read_csv(A/'results'/f)
        iswho='WHO genetic' in label
        for j,adj in enumerate([False,True]):
            a='MARCS'+('+WHO genetic' if iswho else '')+('+'+('IPSS-M' if comp!='Tazi' else 'ELN2022') if adj else '')+'+age+sex'
            b=comp+('+'+('IPSS-M' if comp!='Tazi' else 'ELN2022') if adj else '')+'+age+sex'
            for metric,(x0,x1,lo,hi) in regions.items():
                z=d[(d.tau==5)&(d.metric==metric)&d.population.str.contains(pop,regex=False)&(d.model_A==a)&(d.model_B==b)]
                assert len(z)==1,(label,a,b,metric,len(z))
                z=z.iloc[0];v=float(z.diff_corrected);low=float(z.ci_lo);high=float(z.ci_hi)
                assert lo<=low<=high<=hi,(label,metric,low,high)
                py=y+(1 if not adj else -11);colour='#0072B2' if not adj else '#D55E00'
                xx=lambda n:x0+(n-lo)/(hi-lo)*(x1-x0)
                cv.setStrokeColor(HexColor(colour));cv.setFillColor(HexColor(colour));cv.setLineWidth(1);cv.line(xx(low),py,xx(high),py);cv.circle(xx(v),py,2.5,fill=1,stroke=0)
                source.append({'row':label,'metric':metric,'model_A':a,'model_B':b,'estimate':v,'lo':low,'hi':high,'source':f})
    txt(cv,'MARCS - comparator',345,38,7,'center');txt(cv,'MARCS - comparator',569,38,7,'center')
    txt(cv,'Higher favors MARCS',345,27,7,'center');txt(cv,'Lower favors MARCS',569,27,7,'center')
    txt(cv,'Class + age + sex',7,39,7.5,col='#0072B2');txt(cv,'+ IPSS-M (MDS) or ELN2022 (AML)',7,27,7.5,col='#D55E00')
    txt(cv,'500 paired bootstrap resamples; optimism-corrected estimates and 95% intervals. Rare groups pooled for estimation.',7,13,6.7)
    txt(cv,'Intervals crossing zero do not establish equivalence.',7,3,6.7)
    cv.save();pd.DataFrame(source).to_csv(F/'main/Figure3_source.csv',index=False);return path

def resolution_figures():
    """Repair the inherited k=9/k=10 figure mismatch using exact archived cells."""
    from docx import Document
    from docx.table import Table
    from docx.oxml.ns import qn
    cf=pd.read_csv(ROOT/'pipeline/core_analyses/tables/B4_confusion_k9_x_k10.csv').set_index('k9_class')
    mp=pd.read_csv(ROOT/'pipeline/core_analyses/tables/B4_k10_to_k9_mapping.csv')
    mp['ord']=mp.mapped_k9_class.map(lambda x:classes.index(x));mp=mp.sort_values(['ord','jaccard'],ascending=[True,False]);order=mp.k10.astype(str).tolist()
    assert cf.loc[classes].sum().sum()==7180
    path=F/'supplementary/k9_k10_crosstab.pdf';cv=canvas.Canvas(str(path),pagesize=(680,370))
    txt(cv,'k = 10 cluster identifiers and patient counts',435,349,10,'center',True)
    x0=220;top=310;cw=39;rh=28
    for j,k in enumerate(order):txt(cv,f'{k}\n({int(mp.set_index("k10").loc[int(k),"n_k10"]):,})',x0+cw*(j+.5),332,7.5,'center')
    for i,k in enumerate(classes):
        y=top-rh*(i+1);total=int(cf.loc[k].sum());name=disp[k]+f' ({total:,})'
        txt(cv,name,209,y+10,8,'right')
        for j,col in enumerate(order):
            val=int(cf.loc[k,col]);share=val/total;rgb=[(1-share)+share*v for v in (0,.373,.451)]
            cv.setFillColor(Color(*rgb));cv.setStrokeColor(HexColor('#ffffff'));cv.setLineWidth(.6);cv.rect(x0+j*cw,y,cw,rh,fill=1,stroke=1)
            if val:txt(cv,str(val),x0+cw*(j+.5),y+10,8,'center',col='#ffffff' if share>.5 else '#222222')
    txt(cv,'Cells show patients; shading is the share of the MARCS class.',220,30,7.5)
    txt(cv,'Columns are ordered by the best-matching MARCS class; original k=10 identifiers are retained.',220,17,7)
    cv.save();cf.loc[classes,order].to_csv(F/'supplementary/k9_k10_crosstab_source.csv')
    tabs=json.loads((IN/'k9_k10_sensitivity_tables.json').read_text())['tables']
    assert len(tabs)==9
    def triples(s):
        ns=re.findall(r'\d+(?:\.\d+)?',s);return [float(x) for x in ns[:3]] if len(ns)>=3 else None
    def idof(s,k):
        return int(re.match(r'k10-(\d+)',s).group(1)) if k==10 else canonical(s)
    hr={(int(r[0]),r[1],idof(r[2],int(r[0]))):triples(r[3]) for r in tabs[4][1:]}
    cif={(int(r[0]),idof(r[1],int(r[0]))):triples(r[5]) for r in tabs[3][1:]}
    pairs=[('TP53-complex',3),('RUNX1/BCOR high-blast',5),('U2AF1/ASXL1 dysplastic',2),('low-blast myelodysplastic/CMML-like',None),('SF3B1-dominant low-blast MDS',10),('oligomutated MDS/AML',4)]
    path=F/'supplementary/FigureS17.pdf';cv=canvas.Canvas(str(path),pagesize=(680,540))
    txt(cv,'Sensitivity to class resolution',340,524,11,'center',True)
    txt(cv,'A  Cause-specific hazards',8,503,9,bold=True);txt(cv,'B  Five-year AML incidence',542,503,8,bold=True)
    txt(cv,'AML transformation',265,477,8,'center');txt(cv,'Death without AML',439,477,8,'center');txt(cv,'Percent',610,477,8,'center')
    cv.setFillColor(HexColor('#222222'));cv.circle(15,482,2.6,fill=1,stroke=0);txt(cv,'k=9',23,479,7)
    cv.setStrokeColor(HexColor('#D55E00'));cv.setFillColor(HexColor('#ffffff'));cv.circle(62,482,2.6,fill=1,stroke=1);txt(cv,'k=10',70,479,7)
    logx=lambda z,a,b:a+(math.log10(z)-math.log10(.1))/(math.log10(6)-math.log10(.1))*(b-a)
    for a,b in [(190,342),(365,517)]:
        cv.setStrokeColor(HexColor('#999999'));cv.setLineWidth(.3);cv.line(logx(1,a,b),312,logx(1,a,b),466)
        for v in [.1,.3,1,3,6]:txt(cv,str(v),logx(v,a,b),298,7,'center')
    for v in [0,25,50]:txt(cv,str(v),550+v/50*114,298,7,'center')
    rows=[]
    for i,(k,k10) in enumerate(pairs):
        y=452-i*26;txt(cv,disp[k],179,y-2,7.6,'right')
        for level,key,dy in [(9,k,4),(10,k10,-4)]:
            if key is None:continue
            colour='#222222' if level==9 else '#D55E00'
            for model,a,b in [('csHR AML',190,342),('csHR death w/o AML',365,517)]:
                vals=[1,1,1] if k=='oligomutated MDS/AML' else hr.get((level,model,key))
                if vals:
                    v,lo,hi=vals;cv.setStrokeColor(HexColor(colour));cv.setLineWidth(.7);cv.line(logx(lo,a,b),y+dy,logx(hi,a,b),y+dy);cv.setFillColor(HexColor(colour if level==9 else '#ffffff'));cv.circle(logx(v,a,b),y+dy,2.5,fill=1,stroke=1)
            vals=cif.get((level,key))
            if vals:
                v,lo,hi=vals;cv.setStrokeColor(HexColor(colour));cv.line(550+lo/50*114,y+dy,550+hi/50*114,y+dy);cv.setFillColor(HexColor(colour if level==9 else '#ffffff'));cv.circle(550+v/50*114,y+dy,2.5,fill=1,stroke=1)
            rows.append({'class':disp[k],'k':level,'AML_HR':hr.get((level,'csHR AML',key)),'death_HR':hr.get((level,'csHR death w/o AML',key)),'CIF_percent':vals})
    txt(cv,'Hazard ratios vs oligomutated or oligomutated-like, logarithmic scale',190,283,7)
    txt(cv,'C  Selected class-by-cause tests',8,260,9,bold=True);txt(cv,'k=9',313,242,8,'right',True);txt(cv,'k=10',382,242,8,'right',True)
    trans=str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹⁻','0123456789-')
    ptext=lambda s:s.translate(trans).replace('×10','e')
    tests=[]
    for label,match in [('Whole IWG-PM, age by cause','age x cause'),('Whole IWG-PM, IPSS-M by cause','with IPSS-M'),('IPSS-M low + very low','low + very low'),('IPSS-M high + very high','very high + high')]:
        out=[]
        for level in [9,10]:
            rr=[r for r in tabs[5][1:] if int(r[0])==level and match in r[1]];assert len(rr)==1,(label,level);out.append(rr[0][-1])
        tests.append({'test':label,'p9':out[0],'p10':out[1]})
        y=222-28*(len(tests)-1);txt(cv,label,8,y,7.6);txt(cv,ptext(out[0]),313,y,7.6,'right');txt(cv,ptext(out[1]),382,y,7.6,'right')
    txt(cv,'D  Incremental OS concordance',420,260,9,bold=True)
    dpoints=[]
    selections=[('Tazi AML: ELN2022 + age + counts','AML, Tazi (n=3,096)','ELN2022 + age + counts'),('MDS: IPSS-M + age','MDS, IWG-PM (n=2,201)','IPSS-M score + age'),('MDS: IPSS-M + age + counts','MDS, IWG-PM (n=2,201)','IPSS-M score + age + counts')]
    for i,(lab,pop,ref) in enumerate(selections):
        rr=[r for r in tabs[7][1:] if r[1]==pop and r[2]==ref]
        if len(rr)!=2:
            rr=[r for r in tabs[7][1:] if ('Tazi' in r[1] if 'Tazi' in pop else 'MDS' in r[1]) and r[2]==ref]
        assert len(rr)==2,(lab,rr)
        y=222-i*44;txt(cv,lab,420,y+12,7.1)
        for r in rr:
            level=int(r[0]);value=float(r[-1]);x=455+value/.025*205;yy=y+(3 if level==9 else -5);col='#222222' if level==9 else '#D55E00';cv.setStrokeColor(HexColor(col));cv.setFillColor(HexColor(col if level==9 else '#ffffff'));cv.circle(x,yy,2.6,fill=1,stroke=1);dpoints.append({'label':lab,'k':level,'delta_C':value})
    for v in [0,.01,.02]:txt(cv,f'{v:.2f}',455+v/.025*205,108,7,'center')
    txt(cv,'Optimism-corrected concordance increase',455,95,7)
    txt(cv,'Exact frozen values from Supplementary Table S19. Panel D shows point estimates; confidence intervals were not available in that table.',8,59,7)
    txt(cv,'The k=10 solution has no distinct TET2-dominant counterpart. Hazard and incidence bars show the supplied 95% intervals.',8,46,7)
    cv.save();(F/'supplementary/FigureS17_source.json').write_text(json.dumps({'source':'data/figure_inputs/k9_k10_sensitivity_tables.json (Supplementary Table S19)','panels_AB':rows,'panel_C':tests,'panel_D':dpoints},indent=2))

def main():
    """Rebuild the k = 9 / k = 10 figure (Supplementary Figure S17) and its cross-tabulation."""
    (F/'supplementary').mkdir(parents=True,exist_ok=True)
    resolution_figures()
    print('Written to',F/'supplementary')

if __name__=='__main__':main()
