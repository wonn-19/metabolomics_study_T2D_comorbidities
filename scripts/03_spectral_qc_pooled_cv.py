"""Pooled-QC coefficients of variation (%) for selected metabolite windows.
Spectra are aligned on the alpha-glucose doublet, PQN-normalised, and integrated over fixed windows.
Batch 2 (R3): only QCs with run order <= 768 are used (later QCs were unstable).
Inputs : data/spectra/xal_*.mat, ppm_*.mat, Sample_sheet_1.xlsx (R3), sample_info_448_R2.csv (R2)
"""
import numpy as np, pandas as pd
from config import DATA
from spectra_io import load
def prep(run):
    X,p=load(run)
    if run=='R3':
        s=pd.read_excel(DATA/'spectra'/'Sample_sheet_1.xlsx'); qc=((s.Sample.astype(str).str.strip()=='QC')&(s.runorder<=768)).values
    else:
        s=pd.read_csv(DATA/'spectra'/'sample_info_448_R2.csv'); s=s[s['sample id']!='KK01734'].reset_index(drop=True); qc=(s['sample id']=='QC').values
    med=np.median(X,0); m=(p>5.20)&(p<5.30)
    seg=med[m]; ref=np.average(p[m],weights=np.clip(seg-np.percentile(seg,50),0,None)**2)
    m=(p>ref-0.015)&(p<ref+0.015); step=np.median(np.diff(p)); Xa=np.empty(X.shape)
    for i,x in enumerate(X):
        seg=x[m]; c=np.average(p[m],weights=np.clip(seg-np.percentile(seg,20),0,None)**2)
        Xa[i]=np.roll(x,-int(round((c-ref)/step)))
    pref=5.233  # put axis on glucose-referenced scale
    q=p-(ref-pref)
    keep=((q>0.5)&(q<9.0))&~((q>4.5)&(q<5.1))
    r=np.median(Xa[~qc][:,keep],0); pos=r>np.percentile(r,30)
    f=np.median(Xa[:,keep][:,pos]/r[pos],1)
    return Xa/f[:,None],q,qc,s
for run in ['R2','R3']:
    Xn,q,qc,s=prep(run); med=np.median(Xn[~qc],0)
    def loc(lo,hi):
        m=(q>lo)&(q<hi); return q[m][np.argmax(med[m])]
    out={}
    win={'Lactate (1.33 d)':(1.315,1.345),'Alanine (1.48 d)':(1.465,1.495),'Glucose α (5.23 d)':(5.222,5.244),
         'Valine (1.04 d)':(1.025,1.06),'Creatinine (4.05 s)':(4.04,4.06),'Citrate (2.54 d)':(2.52,2.56),'Glutamine (2.45)':(2.42,2.48),'Acetate (1.92 s)':(1.912,1.928),'Glycine (3.56 s)':(3.552,3.562)}
    for k,(lo,hi) in win.items():
        m=(q>lo)&(q<hi); a=Xn[:,m].sum(1); out[k]=100*a[qc].std(ddof=1)/a[qc].mean()
    print(run,'nQC',qc.sum(),{k:round(v,1) for k,v in out.items()})
    # check where lactate peak sits
    print('  lactate max at',round(loc(1.28,1.38),4),'alanine at',round(loc(1.44,1.52),4))
