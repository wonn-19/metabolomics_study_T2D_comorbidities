"""Graphical abstract (Elsevier size, 1328 x 531 px). Uses the batch-1 median spectrum.
Outputs: results/figures/Graphical_abstract_paper1.*
"""
import numpy as np, scipy.io as sio, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Circle, Rectangle, Ellipse, FancyArrowPatch
plt.rcParams['font.family']='Liberation Sans'
from config import FIGURES
from spectra_io import load
X, p = load('R2'); med = np.median(X, 0)   # median spectrum of batch 1

W,H=13.28,5.31
fig=plt.figure(figsize=(W,H)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(0,H); ax.axis('off')
NAVY='#1F3A5F'; TEAL='#2A9D8F'; CORAL='#E76F51'; GOLD='#E9C46A'; MINT='#8FD3C1'
C_H='#5B8DB8'; C_DM='#E9A23B'; C_HT='#D1495B'; C_CKD='#6A4C93'
def rbox(x,y,w,h,ec,fc,lw=1.6,r=0.12):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',ec=ec,fc=fc,lw=lw))
def arr(x1,y1,x2,y2,c=NAVY,lw=2):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=14,lw=lw,color=c))
# ---------- title
ax.text(0.18,H-0.22,'Plasma ¹H NMR metabolomics of type 2 diabetes with hypertension or CKD in Northeast Thailand',
        fontsize=13.5,fontweight='bold',color=NAVY,va='top')
# ---------- chevron workflow bar (top)
steps=['Participants','Fasting plasma','600 MHz ¹H NMR','Spectral processing','Statistics & ML']
cols=['#F6C7B6','#F2A98F','#EE8C69','#E76F51','#D4553A']
x0,y0,cw,ch=0.18,4.38,2.48,0.42
for i,(s,c) in enumerate(zip(steps,cols)):
    x=x0+i*(cw+0.04); tip=0.22
    pts=[(x,y0),(x+cw,y0),(x+cw+tip,y0+ch/2),(x+cw,y0+ch),(x,y0+ch)] if i==0 else [(x,y0),(x+cw,y0),(x+cw+tip,y0+ch/2),(x+cw,y0+ch),(x,y0+ch),(x+tip,y0+ch/2)]
    ax.add_patch(Polygon(pts,closed=True,fc=c,ec='none'))
    ax.text(x+cw/2+(0.11 if i else 0),y0+ch/2,s,ha='center',va='center',fontsize=10.5,fontweight='bold',color='white' if i>1 else NAVY)
# ---------- panel 1: STROBE
px,py,pw,ph=0.18,0.62,3.55,3.55
rbox(px,py,pw,ph,'#7FB77E','#EEF7EC')
ax.text(px+0.15,py+ph-0.12,'Study population (STROBE)',fontsize=11,fontweight='bold',color='#2E6B2D',va='top')
def sbox(y,txt,fc='white',h=0.42,fs=8.6,bold=False):
    rbox(px+0.2,y,1.95,h,'#4F8A4E',fc,lw=1.1,r=0.06)
    ax.text(px+0.2+0.975,y+h/2,txt,ha='center',va='center',fontsize=fs,fontweight='bold' if bold else 'normal',color='#1E3D1E',linespacing=1.25)
def xbox(y,txt,h=0.42):
    ax.text(px+2.28,y+h/2,txt,ha='left',va='center',fontsize=7.6,color='#555555',linespacing=1.2)
    ax.plot([px+1.175,px+2.24],[y+h/2,y+h/2],color='#4F8A4E',lw=0.9,ls=(0,(2,1.5)))
ys=[3.2,2.4,1.6]
sbox(ys[0],'Community health centres\nn = 1,393')
sbox(ys[1],'Four study groups\nn = 828')
sbox(ys[2],'Usable NMR spectra\nn = 733',fc='#D8EED6',bold=True)
for a,b in [(ys[0],ys[1]),(ys[1],ys[2])]:
    arr(px+1.175,a,px+1.175,b+0.42,c='#4F8A4E',lw=1.3)
xbox((ys[0]+ys[1]+0.42)/2-0.21,'HT / HT-CKD /\nother, 565')
xbox((ys[1]+ys[2]+0.42)/2-0.21,'No usable\nspectrum, 95')
# group chips
g=[('Healthy','330',C_H),('DM','199',C_DM),('DM_HT','124',C_HT),('DM_CKD','80',C_CKD)]
for i,(n,v,c) in enumerate(g):
    x=px+0.2+i*0.81
    rbox(x,0.82,0.74,0.58,c,c,lw=0,r=0.08)
    ax.text(x+0.37,1.19,n,ha='center',va='center',fontsize=8.2,color='white',fontweight='bold')
    ax.text(x+0.37,0.97,'n = '+v,ha='center',va='center',fontsize=8,color='white')
arr(px+pw,py+ph/2+0.2,px+pw+0.3,py+ph/2+0.2)
# ---------- panel 2: methods (icons + spectrum)
qx,qy,qw,qh=4.03,0.62,3.55,3.55
rbox(qx,qy,qw,qh,'#7AA6D6','#EDF4FB')
ax.text(qx+0.15,qy+qh-0.12,'NMR workflow',fontsize=11,fontweight='bold',color=NAVY,va='top')
# tube icon
tx,ty=qx+0.35,2.75
ax.add_patch(Rectangle((tx,ty),0.12,0.85,fc='white',ec='#555',lw=1)); ax.add_patch(Rectangle((tx,ty),0.12,0.35,fc='#F4D35E',ec='#555',lw=1))
ax.add_patch(Rectangle((tx-0.02,ty+0.85),0.16,0.1,fc=TEAL,ec='#555',lw=1))
ax.text(tx+0.06,ty-0.12,'Plasma',ha='center',va='top',fontsize=7.8)
arr(tx+0.25,3.15,tx+0.6,3.15,lw=1.4)
# magnet icon
mx,my=qx+1.25,2.75
for lx in (mx+0.05,mx+0.43):
    ax.add_patch(Rectangle((lx,my-0.02),0.14,0.34,fc='#3C4E8C',ec='none'))
ax.add_patch(Rectangle((mx,my+0.3),0.62,0.62,fc='#B8BEC6',ec='#555',lw=1))
ax.add_patch(Ellipse((mx+0.31,my+0.92),0.62,0.14,fc='#D5DAE0',ec='#555',lw=1))
ax.text(mx+0.31,my+0.6,'NMR',ha='center',va='center',fontsize=9,fontweight='bold',color='#222')
ax.text(mx+0.31,my-0.12,'600 MHz CPMG',ha='center',va='top',fontsize=7.8)
arr(mx+0.72,3.15,mx+1.05,3.15,lw=1.4)
# spectrum inset (real median spectrum, batch 1)
sax=fig.add_axes([(qx+2.35)/W,2.62/H,1.1/W,1.05/H])
m=(p>0.6)&(p<4.6)|((p>5.15)&(p<5.3))
pp=p.copy(); y=med.copy(); y[~m]=np.nan
sc=np.nanpercentile(y[(p>0.6)&(p<4.6)],99.6)
sax.plot(pp,np.clip(y/sc,None,1.0),color=CORAL,lw=0.6)
sax.set_xlim(4.6,0.6); sax.set_ylim(-0.02,1.02); sax.set_yticks([]); sax.set_xticks([4,3,2,1])
sax.tick_params(labelsize=6.5,length=2,pad=1); sax.set_xlabel('δ ¹H (ppm)',fontsize=6.8,labelpad=1)
for s in ['top','right','left']: sax.spines[s].set_visible(False)
sax.patch.set_alpha(0)
# methods text
mtxt=('•  38 metabolite features quantified\n'
      '•  PQN normalisation + ComBat (2 batches)\n'
      '•  Age- and sex-adjusted regression (FDR)\n'
      '•  PLS-DA / OPLS-DA (1,000 permutations)\n'
      '•  Random forest, cross-validated AUC')
ax.text(qx+0.2,2.15,mtxt,fontsize=8.6,va='top',linespacing=1.6,color='#1E2F45')
arr(qx+qw,py+qh/2+0.2,qx+qw+0.3,py+qh/2+0.2)
# ---------- panel 3: findings
rx,ry,rw,rh=7.88,0.62,5.22,3.55
rbox(rx,ry,rw,rh,'#D98BC6','#FBEFF8')
ax.text(rx+0.15,ry+rh-0.12,'Key findings',fontsize=11,fontweight='bold',color='#7A2E6A',va='top')
# shared signature sub-box
rbox(rx+0.18,1.68,2.55,2.15,'#B76BA3','white',lw=1.1,r=0.08)
ax.text(rx+1.455,3.7,'Shared T2D signature',ha='center',va='center',fontsize=9.5,fontweight='bold',color='#7A2E6A')
ax.text(rx+1.455,3.47,'(all 3 diabetic groups vs Healthy)',ha='center',va='center',fontsize=7.6,color='#555')
up=['Glucose','Isoleucine']; dn=['Histidine','Creatine']
for i,mn in enumerate(up):
    ax.text(rx+0.4,3.12-i*0.3,'▲',color=CORAL,fontsize=10,va='center'); ax.text(rx+0.65,3.12-i*0.3,mn,fontsize=9,va='center')
for i,mn in enumerate(dn):
    ax.text(rx+1.6,3.12-i*0.3,'▼',color=C_H,fontsize=10,va='center'); ax.text(rx+1.85,3.12-i*0.3,mn,fontsize=9,va='center')
ax.text(rx+1.455,2.2,'Features changed (FDR < 0.05)',ha='center',fontsize=7.8,color='#555')
for i,(n,v,c) in enumerate([('DM',18,C_DM),('DM_HT',12,C_HT),('DM_CKD',12,C_CKD)]):
    x=rx+0.38+i*0.75; bw=0.5; bh=v/18*0.0+0.0
    ax.text(x+0.25,1.92,f'{v}',ha='center',va='center',fontsize=12,fontweight='bold',color=c)
    ax.text(x+0.25,1.77,n,ha='center',va='center',fontsize=7.2,color='#333')
# AUC sub-box
bx=rx+2.9
rbox(bx,1.68,2.15,2.15,'#B76BA3','white',lw=1.1,r=0.08)
ax.text(bx+1.075,3.7,'Classification (AUC)',ha='center',va='center',fontsize=9.5,fontweight='bold',color='#7A2E6A')
bars=[('Diabetes vs\nHealthy',0.88,NAVY),('without\nglucose',0.82,TEAL),('Between\ndiabetic groups',0.68,'#B0B0B0')]
for i,(lab,v,c) in enumerate(bars):
    yb=3.22-i*0.5
    ax.add_patch(Rectangle((bx+0.95,yb),1.0*v,0.26,fc=c,ec='none'))
    ax.text(bx+0.9,yb+0.13,lab,ha='right',va='center',fontsize=7.1,linespacing=1.05)
    ax.text(bx+0.95+v-0.04,yb+0.13,('0.50–0.68' if i==2 else f'{v:.2f}'),ha='right',va='center',fontsize=7.6,color='white',fontweight='bold')
ax.plot([bx+0.95+0.5]*2,[2.12,3.55],color='#888',lw=0.8,ls=':'); ax.text(bx+1.45,1.97,'chance 0.5',ha='center',fontsize=6.6,color='#777')
# conclusion
rbox(rx+0.18,0.78,4.87,0.75,'#7A2E6A','#7A2E6A',lw=0,r=0.08)
ax.text(rx+2.615,1.155,'T2D carries a reproducible plasma metabolic signature;\ncoexisting hypertension and early CKD add little detectable change.',
        ha='center',va='center',fontsize=9.3,color='white',fontweight='bold',linespacing=1.35)
# footer
ax.text(0.18,0.3,'DM, type 2 diabetes; HT, hypertension; CKD, chronic kidney disease; PQN, probabilistic quotient normalisation; FDR, false discovery rate; AUC, area under the ROC curve.',
        fontsize=7.4,color='#555',va='center')
for e,d in [('png',300),('pdf',300),('tiff',300)]:
    fig.savefig(FIGURES/('Graphical_abstract_paper1.'+e),dpi=d,facecolor='white')
fig.savefig(FIGURES/'Graphical_abstract_paper1_1328x531.png',dpi=100,facecolor='white')
