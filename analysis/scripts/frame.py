import sys;sys.path.insert(0,'v2')
from rv import *
src=pd.read_csv('v2/src.csv',dtype={'source_id':str}).set_index('source_id'); r2=pd.read_csv('v2/rvs2.csv',dtype={'source_id':str}).set_index('source_id'); r1=pd.read_csv('v2/rvs.csv',dtype={'source_id':str}).set_index('source_id')
R=pd.read_csv('v2/blind.csv',dtype={'tic':str}); R=R[R.elig]; R['sid']=[S.loc[t].gaia2 for t in R.tic]
for _,r in R.iterrows():
    if not os.path.exists(f'v2/ep/{r.sid}.rv'): continue
    t,W,F,E=load(r.sid); ok=np.isfinite(F).mean(1)>.85; t=t[ok]; F=F[ok]; v=np.loadtxt(f'v2/ep/{r.sid}.rv'); m=np.nanmedian(F,0)
    out=[]
    for l0 in (849.80,854.44,866.45):           # Ca II vacuum
        w=(W>l0-1.)&(W<l0+1.); y=1-m[w]/np.nanpercentile(m[(W>l0-2)&(W<l0+2)],90); y=np.clip(y-.5*np.nanmax(y),0,None); out.append(((np.nansum(y*W[w])/np.nansum(y))/l0-1)*C)
    # Earth-motion leak: correlate velocities with annual terms
    a=np.c_[np.ones(len(v)),np.sin(2*np.pi*v[:,0]/365.25),np.cos(2*np.pi*v[:,0]/365.25)]; c=np.linalg.lstsq(a,v[:,1],rcond=None)[0]
    q=src.loc[r.sid]; print(f'{r.Name:22s} DR4 RV {q.radial_velocity:7.1f}  CaII centroids {np.round(out,1)}  sd mine {v[:,1].std():5.1f}  DR4 sd {r2.rv_std_dev.get(r.sid,np.nan):5.1f} rob {r2.rv_std_dev_robust.get(r.sid,np.nan):5.1f} uwe {r2.rv_uwe.get(r.sid,np.nan):4.1f} Teff {r2.rv_template_teff.get(r.sid,np.nan):6.0f} annual {np.hypot(*c[1:]):4.1f} scanAsig {r2.scan_angle_signal_significance.get(r.sid,np.nan):4.1f}')
