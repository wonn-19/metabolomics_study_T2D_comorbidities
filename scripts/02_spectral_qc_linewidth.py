"""Linewidth (FWHM, Hz) of the alpha-glucose anomeric doublet in every spectrum.
Lorentzian-doublet fit with linear baseline; spectra with fit R2 > 0.95 are summarised.
Inputs : data/spectra/xal_R2.mat, xal_R3.mat, ppm_R2.mat, ppm_R3.mat
Outputs: results/tables/glucose_linewidth_R2.csv, _R3.csv (+ summary printed)
"""
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
from scipy.signal import find_peaks
from config import SF_MHZ as SF, TABLES
from spectra_io import load
def lor(x,c,w): return (w/2)**2/((x-c)**2+(w/2)**2)
def model(x,a1,a2,c,J,w,b0,b1): return a1*lor(x,c-J/2,w)+a2*lor(x,c+J/2,w)+b0+b1*(x-c)
def outer_hwhm(x,hz,i,base,side):
    half=base+(x[i]-base)/2; j=i
    while 0<j<len(x)-1 and x[j]>half: j+=side
    xa,xb=x[j-side],x[j]; ha,hb=hz[j-side],hz[j]
    hc=ha+(half-xa)*(hb-ha)/(xb-xa); return abs(hc-hz[i])*2
for run,(lo,hi) in {'R2':(5.215,5.252),'R3':(5.245,5.285)}.items():
    X,p=load(run); hz=(p-5.0)*SF; m=(p>lo)&(p<hi); xs=hz[m]; res=[]
    for x in X:
        y=x[m]; base=np.percentile(x[(p>lo-0.03)&(p<hi+0.03)],2)
        pk,_=find_peaks(y,distance=8); pk=pk[np.argsort(y[pk])[::-1][:2]]; pk=np.sort(pk)
        if len(pk)<2: res.append((np.nan,)*5); continue
        c0=xs[pk].mean(); J0=abs(np.diff(xs[pk]))[0]
        ow=np.mean([outer_hwhm(x,hz,np.where(m)[0][pk[0]],base,-1),outer_hwhm(x,hz,np.where(m)[0][pk[1]],base,+1)])
        try:
            pr,_=curve_fit(model,xs,y,p0=[y[pk[0]],y[pk[1]],c0,J0,1.5,base,0],bounds=([0,0,c0-3,2.5,0.3,-np.inf,-np.inf],[np.inf,np.inf,c0+3,5.5,15,np.inf,np.inf]),maxfev=20000)
            fit=model(xs,*pr); r2=1-((y-fit)**2).sum()/((y-y.mean())**2).sum()
        except Exception: pr=[np.nan]*7; r2=np.nan
        res.append((pr[4],pr[3],r2,ow,J0))
    res=pd.DataFrame(res,columns=['lw_fit_Hz','J_fit','R2fit','lw_outerHWHMx2_Hz','J_peaks']); res.to_csv(TABLES/f'glucose_linewidth_{run}.csv',index=False)
    g=res[res.R2fit>0.95]
    q=lambda s:'%.2f (IQR %.2f–%.2f)'%(s.median(),s.quantile(.25),s.quantile(.75))
    print(run,len(res),'| fit (R2>0.95, n=%d):'%len(g),q(g.lw_fit_Hz),'| fit all:',q(res.lw_fit_Hz),'| outer-HWHMx2 all:',q(res.lw_outerHWHMx2_Hz),'| J',round(res.J_peaks.median(),2))
