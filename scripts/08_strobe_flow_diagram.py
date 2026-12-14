"""STROBE participant flow diagram (manuscript Figure 1). Counts are typed in from the clinical and
NMR files; bracketed fields are filled in by hand. Output: results/figures/STROBE_flow_diagram.png/.pdf/.svg
"""
from config import FIGURES
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams['font.family']='Liberation Sans'
fig,ax=plt.subplots(figsize=(9.8,12.4)); ax.set_xlim(0,100); ax.set_ylim(0,136); ax.axis('off')
EDGE='#1F3A5F'; FILL='#EEF3F8'; XF='#FAFAFA'; PH='#B5452B'
def box(x,y,w,h,txt,fill=FILL,fs=9.5,ha='center'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=1.2',lw=1.2,ec=EDGE,fc=fill))
    ax.text(x+w/2 if ha=='center' else x+2,y+h/2,txt,ha=ha,va='center',fontsize=fs,linespacing=1.5)
def arrow(x1,y1,x2,y2):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=12,lw=1.2,color=EDGE))
CX=26; L=4; W=44; RX=55; RW=42
def excl(ymid,h,txt,fs=9):
    box(RX,ymid-h/2,RW,h,txt,fill=XF,ha='left',fs=fs); ax.plot([CX,RX],[ymid,ymid],color=EDGE,lw=1.2)
B1=(122,12); B2=(100,8); B3=(70,11); B4=(31,13)
box(L,*B1[:1],W,B1[1],'Adults recruited and sampled at community\nhealth centres, northeast Thailand\n(exclusion criteria applied at recruitment)\n(n = 1,404)')
box(L,B2[0],W,B2[1],'Participants in the clinical dataset\n(n = 1,393)')
box(L,B3[0],W,B3[1],'Eligible participants in four groups\n(n = 828)\nHealthy 380 · DM 222 · DM_HT 142 · DM_CKD 84')
box(L,B4[0],W,B4[1],'Included in the analysis (n = 733)\nHealthy 330 · DM 199\nDM_HT 124 · DM_CKD 80\n(batch 1 n = 250; batch 2 n = 483)',fill='#DCE8F3')
arrow(CX,B1[0],CX,B2[0]+B2[1]); excl(115,8,'Excluded (n = 11)\n[reason, e.g. staff, pilot or test records]')
arrow(CX,B2[0],CX,B3[0]+B3[1]); excl(90.5,16,'Excluded (n = 565)\nNot in the four study groups:\n   hypertension without diabetes, 435\n   hypertension and CKD without diabetes, 122\n   other diagnoses, 8 (stroke 4, CKD only 2,\n   SLE 1, heart disease 1)')
arrow(CX,B3[0],CX,B4[0]+B4[1]); excl(57,28,
 'Excluded (n = 95)\n'
 'Healthy 50 (13.2%) · DM 23 (10.4%)\nDM_HT 18 (12.7%) · DM_CKD 4 (4.8%)\n\n'
 'No spectrum acquired in batch 1 or 2: n = [  ]\n\n'
 'Failed spectral QC: n = [  ]\n'
 '   dilution (PQN factor >2× or <0.5×), [  ]\n'
 '   misalignment (glucose shift >0.02 ppm), [  ]\n'
 '   poor water suppression, 1')
arrow(CX,B4[0],CX,24)
box(L,1,93,23,'Analysis sets\n'
 '•  Univariate tests, PLS-DA/OPLS-DA and metabolite classifiers: n = 733\n'
 '•  Age- and sex-adjusted models: n = 708 (age missing for 25)\n'
 '•  BMI- and lipid-adjusted models and clinical-factor classifiers: n = 611\n'
 '•  Clinical correlations (diabetic groups): HbA1c n = 202, FPG n = 148, eGFR n = 223, albuminuria n = 84\n'
 '•  Medication sensitivity analysis: participants with medication records, n = 178\n'
 '    (DM 59, DM_HT 43, DM_CKD 76)',fs=9,ha='left')
for y,t in [(128,'Enrolment'),(98,'Eligibility'),(57,'Spectral QC'),(12.5,'Analysis')]:
    ax.text(1,y,t,rotation=90,ha='center',va='center',fontsize=10,fontweight='bold',color=EDGE)
for e in ['png','pdf','svg']:
    plt.savefig(FIGURES/('STROBE_flow_diagram.'+e),dpi=300,bbox_inches='tight',facecolor='white')
