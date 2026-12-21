#!/usr/bin/env python3
"""Replot the class networks (Supplementary Figure S22) with wider rings and aligned panel letters."""
from pathlib import Path
import os,math,json,hashlib,re
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
import pypdfium2 as pdfium

ROOT=Path(__file__).resolve().parents[1]
BASE=Path(os.environ.get('FIG_BASE',ROOT/'results/figure_builds'))
IN=ROOT/'data/figure_inputs/figure1_readability';OUT=BASE/'figures/class_networks'
OUT.mkdir(parents=True,exist_ok=True)
N=pd.read_csv(IN/'network_nodes_exact.csv');E=pd.read_csv(IN/'network_edges_exact.csv')
C=pd.read_csv(ROOT/'data/figure_inputs/classes.csv')
classes=C['class'].tolist();names=dict(zip(C['class'],C.display));pal=dict(zip(C['class'],C.colour))
NUM=ROOT/'figures/supplementary/FigureS22_numbers.csv';L=pd.read_csv(NUM)
typecols={'Gene':'#7F97C2','Cytogenetic lesion':'#064273','Hematological variable':'#E8505B','Covariate':'#3F3F3F'}
W,H=529,826
NODE_RADIUS_SCALE=1.12

def text(cv,s,x,y,size=8.5,font='Helvetica',align='left',angle=0):
 cv.saveState();cv.translate(x,y);cv.rotate(angle);cv.setFillColor(HexColor('#111111'));cv.setFont(font,size)
 if align=='center':cv.drawCentredString(0,0,s)
 elif align=='right':cv.drawRightString(0,0,s)
 else:cv.drawString(0,0,s)
 cv.restoreState()

def rich(cv,s,x,y,size=8.5,bold=False,align='left'):
 parts=re.split(r'(TP53|SRSF2-dominant|NPM1|ASXL1|TET2|SF3B1)',s)
 pieces=[(v,('Helvetica-BoldOblique' if bold else 'Helvetica-Oblique') if i%2 else ('Helvetica-Bold' if bold else 'Helvetica')) for i,v in enumerate(parts) if v]
 total=sum(stringWidth(v,f,size) for v,f in pieces)
 xx=x-total/2 if align=='center' else x
 for v,f in pieces:text(cv,v,xx,y,size,f);xx+=stringWidth(v,f,size)

def net(cv,panel,cx,cy,r=46):
 d=N[N.panel==panel];ed=E[E.panel==panel];positions={};m=len(d)
 for i,row in enumerate(d.itertuples()):
  angle=2*math.pi*i/m+math.pi/2
  positions[row.label]=(math.cos(angle)*r,math.sin(angle)*r,angle)
 cv.saveState();cv.translate(cx,cy)
 cv.setStrokeColor(HexColor('#343434'));cv.setStrokeAlpha(.83);cv.setLineWidth(.6)
 for row in ed.itertuples():
  x0,y0,_=positions[row[2]];x2,y2,_=positions[row[3]]
  qx,qy=(x0+x2)*.075,(y0+y2)*.075
  p=cv.beginPath();p.moveTo(x0,y0)
  p.curveTo(x0+2/3*(qx-x0),y0+2/3*(qy-y0),x2+2/3*(qx-x2),y2+2/3*(qy-y2),x2,y2)
  cv.drawPath(p,stroke=1,fill=0)
 cv.setStrokeAlpha(1)
 for row in d.itertuples():
  x,y,angle=positions[row.label]
  cv.setFillColor(HexColor(typecols[row.type]));cv.setStrokeColor(HexColor('#FFFFFF'));cv.setLineWidth(.35)
  cv.circle(x,y,float(row.size)*NODE_RADIUS_SCALE,fill=1,stroke=1)
  deg=math.degrees(angle)%360;left=90<deg<270
  text(cv,row.label,x*1.12,y*1.12-0.6,8.5,'Helvetica-Oblique' if row.type=='Gene' else 'Helvetica',
       'right' if left else 'left',deg+180 if left else deg)
 cv.restoreState()
 name=names[classes[panel-1]]
 lines={'SF3B1-dominant low-blast MDS':['SF3B1-dominant','low-blast MDS']}.get(name,[name])
 for j,line in enumerate(lines):rich(cv,line,cx,cy-94-j*10,8.6,True,'center')

def histogram(cv):
 totals=L[(L.panel=='B')&(L['item']=='carriers')]
 counts=L[(L.panel=='B')&(L['item']=='carriers_by_class')]
 values={}
 for row in counts.itertuples():
  feature,cl=row.group.split(' | ',1);values[(feature,cl)]=int(row.value)
 order=totals['group'].tolist();x0=54;x1=520;y0=124;y1=212;maxval=max(totals.value)*1.03
 dx=(x1-x0)/len(order);bw=dx*.78
 for j,feature in enumerate(order):
  bottom=y0
  for cl in reversed(classes):
   n=values[(feature,cl)];h=n/maxval*(y1-y0)
   cv.setFillColor(HexColor(pal[cl]));cv.setStrokeColor(HexColor('#6E5E35'));cv.setLineWidth(.3)
   cv.rect(x0+dx*j+(dx-bw)/2,bottom,bw,h,fill=1,stroke=0)
   bottom+=h
  assert sum(values[(feature,cl)] for cl in classes)==int(totals[totals['group']==feature].value.iloc[0])
  disp={'X.8':'+8','complex':'CK','X.17':'-17','X.5':'-5','X.7':'-7','inv.16.':'inv(16)','inv.3.':'inv(3)',
        't.6.9.':'t(6;9)','t.8.21.':'t(8;21)','t.9.11.':'t(9;11)','t.9.22.':'t(9;22)','t.v.11.':'t(v;11)'}.get(feature,feature)
  # Matching genomic feature labels remain italic; cytogenetic labels are plain.
  gene=feature not in ['X.8','complex','X.17','X.5','X.7','inv.16.','inv.3.','t.6.9.','t.8.21.','t.9.11.','t.9.22.','t.v.11.']
  text(cv,disp,x0+dx*(j+.5)+2,y0-4,7.7,'Helvetica-Oblique' if gene else 'Helvetica','right',90)
 cv.setStrokeColor(HexColor('#111111'));cv.setLineWidth(.6)
 cv.line(x0,y0,x1,y0);cv.line(x0,y0,x0,y1)
 for value in [0,400,800,1200,1600]:
  y=y0+value/maxval*(y1-y0)
  cv.line(x0-3,y,x0,y);text(cv,f'{value:,}',x0-5,y-2.6,8,'Helvetica','right')
 for j in range(len(order)):
  x=x0+dx*(j+.5);cv.line(x,y0,x,y0-3)
 text(cv,'Patients with the feature',16,(y0+y1)/2,8.5,'Helvetica','center',90)
 for i,cl in enumerate(classes):
  x=108 if i%2==0 else 324;y=61-(i//2)*11.3
  cv.setFillColor(HexColor(pal[cl]));cv.setStrokeColor(HexColor('#6E5E35'));cv.setLineWidth(.4)
  cv.rect(x,y-1,12,6,fill=1,stroke=0)
  rich(cv,names[cl],x+17,y,8.1)
 return values

def main():
 path=OUT/'class_networks_enlarged.pdf';cv=canvas.Canvas(str(path),pagesize=(W,H))
 text(cv,'A',9.5,H-18,12,'Helvetica-Bold')
 for i in range(1,10):net(cv,i,[91,264.5,438][(i-1)%3],H-83-186*((i-1)//3))
 for x,label in [(86,'Gene'),(163,'Cytogenetic lesion'),(297,'Hematological variable'),(445,'Covariate')]:
  cv.setFillColor(HexColor(typecols[label]));cv.circle(x-8,246,2.5*NODE_RADIUS_SCALE,fill=1,stroke=0)
  text(cv,label,x,243.5,7.6)
 text(cv,'B',9.5,222,12,'Helvetica-Bold');values=histogram(cv);cv.save()
 doc=pdfium.PdfDocument(path);page=doc[0];im=page.render(scale=400/72).to_pil().convert('RGB')
 im.save(path.with_suffix('.png'),dpi=(400,400))
 im.thumbnail((1450,2300));im.save(OUT/'class_networks_enlarged_preview.png');page.close();doc.close()
 # Verify all published network counts against the frozen count ledger.
 checks=[]
 for i,cl in enumerate(classes,1):
  n=len(N[N.panel==i]);e=len(E[E.panel==i]);
  assert n==int(L[(L.panel=='A')&(L['item']=='nodes_shown')&(L['group']==cl)].value.iloc[0])
  assert e==int(L[(L.panel=='A')&(L['item']=='edges')&(L['group']==cl)].value.iloc[0])
  checks.append({'class':cl,'nodes':n,'edges':e})
 audit={'panel_letters_x':{'A':9.5,'B':9.5},'ring_diameter_points':92,'node_label_pt':8.5,
        'histogram_height_points':88,'node_radius_scale':NODE_RADIUS_SCALE,
        'legend_orthography':'Hematological variable (American English)',
        'networks':checks,'histogram_segments':len(values),
        'source_counts_sha256':hashlib.sha256(NUM.read_bytes()).hexdigest(),
        'data_changes':'none; exact retained topology, relative node frequencies and feature counts'}
 (OUT/'class_networks_provenance.json').write_text(json.dumps(audit,indent=2))
 print(path);print(path.with_suffix('.png'));print(json.dumps(audit,indent=2))

if __name__=='__main__':main()
