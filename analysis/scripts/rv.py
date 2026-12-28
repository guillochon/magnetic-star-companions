"""Velocities from DR4 epoch RVS spectra (CCF against the star's own mean), then the DR4 orbit fitted for a signed amplitude."""
import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import sys;sys.path.insert(0,'v2')
import zipfile,io
from blind import *
C=299792.458
def load(sid):
    ph=pd.read_csv(f'v2/ep/{sid}_EPOCH_PHOTOMETRY'); tt=dict(zip(ph.transit_id.astype('int64'),ph.g_obs_time.astype(float)))   # TCB BJD-2455197.5
    z=zipfile.ZipFile(f'v2/ep/{sid}_EPOCH_SPECTRUM_RVS'); T_=[];F=[];E=[]
    for i in z.infolist():
        d=pd.read_csv(io.BytesIO(z.read(i))); tr=int(d.transit_id.iloc[0]); 
        if tr not in tt or not np.isfinite(tt[tr]): continue
        T_.append(tt[tr]+2455197.5-2457000); F.append(d.flux.values.astype(float)); E.append(d.flux_error.values.astype(float)); W=d.wavelength.values.astype(float)
    return np.array(T_),W,np.array(F),np.array(E)
def rvs(sid,it=4):
    t,W,F,E=load(sid); ok=np.isfinite(F).mean(1)>.85; t,F,E=t[ok],F[ok],E[ok]; o=np.argsort(t); t,F,E=t[o],F[o],E[o]
    L=np.log(W); u=np.arange(np.log(847.2),np.log(868.8),2e-5); v=np.zeros(len(t)); ev=np.ones(len(t)); vg=np.arange(-120,121,1.)
    X=[np.where(np.isfinite(f),f,1.) for f in F]; e=np.array([np.nanmedian(q) for q in E])
    x=(u-u.mean())/np.ptp(u)*2; B=np.c_[np.ones_like(x),x,x**2]
    for k in range(it):
        A=np.array([np.interp(u+vi/C,L,f) for vi,f in zip(v,X)]); m=np.median(A,0); g=np.gradient(m,u)
        for i,f in enumerate(X):
            c=[]
            for dv in (vg if k==0 else vg[(vg>v[i]-12)&(vg<v[i]+12)]):
                y=np.interp(u+dv/C,L,f); r=y-m; q=np.linalg.lstsq(B,r,rcond=None)[0]; c.append(((r-B@q)**2).sum())
            G=vg if k==0 else vg[(vg>v[i]-12)&(vg<v[i]+12)]; j=int(np.argmin(c)); 
            if 0<j<len(c)-1: a,b,d=c[j-1:j+2]; v[i]=G[j]+.5*(a-d)/(a-2*b+d)
            else: v[i]=G[j]
            ev[i]=C*e[i]/np.sqrt((g**2).sum()*(2e-5*W.mean()/np.median(np.diff(W))))
        v-=np.median(v)
    return t,v,ev
def fitrv(t,v,ev,o,Prot):
    """v = v0 + s * K-curve + rotation harmonics ; returns s in units of the astrometric prediction (positive = same sense as DR4 angles taken literally)"""
    d=1.; z=lambda T_:o['pred']/AU*kep(T_,o['Porb'],o['ecc'],o['tp'],o['om'])[0]; m=(z(t+d)-z(t-d))/2*149597870.7/86400
    A=[np.ones_like(t),m]+[f(2*np.pi*j*t/Prot) for j in (1,2) for f in (np.sin,np.cos)]; A=np.array(A).T; s=np.ones(len(t))
    w=1/np.hypot(ev,1.)
    for _ in range(15):
        c=np.linalg.lstsq(A*(w*s)[:,None],v*w*s,rcond=None)[0]; r=(v-A@c)*w; sg=1.4826*np.median(abs(r-np.median(r))); s=np.sqrt(1/np.maximum(1,abs(r)/(1.5*sg)))
    V=np.linalg.inv((A*(w*s)[:,None]).T@(A*(w*s)[:,None])); dof=max(1,len(t)-A.shape[1]); x2=((r*s)**2).sum()/dof; return c[1],np.sqrt(V[1,1]*x2),np.ptp(m)/2,sg*np.median(np.hypot(ev,1.)),c,m
def one(sid):
    try: t,v,ev=rvs(sid)
    except Exception as ex: return sid,None,repr(ex)
    np.savetxt(f'v2/ep/{sid}.rv',np.c_[t,v,ev]); return sid,(t,v,ev),''
if __name__=='__main__':
    R=pd.read_csv('v2/blind.csv',dtype={'tic':str}); R=R[R.elig]; R['sid']=[S.loc[t].gaia2 for t in R.tic]
    l=[s for s in R.sid if os.path.exists(f'v2/ep/{s}_EPOCH_SPECTRUM_RVS') and os.path.exists(f'v2/ep/{s}_EPOCH_PHOTOMETRY') and not os.path.exists(f'v2/ep/{s}.rv')]
    with Pool(4) as q: [print(s,m) for s,r,m in q.map(one,l,chunksize=1) if m]
    for _,r in R.iterrows():
        f=f'v2/ep/{r.sid}.rv'
        if not os.path.exists(f): continue
        t,v,ev=np.loadtxt(f).T; o=orbit(r.sid,r.Prot); s,es,K,rms,c,m=fitrv(t,v,ev,o,r.Prot); print(f'{r.Name:22s} n={len(t):3d} ev {np.median(ev):5.2f} rms {rms:5.2f} Kpred {K:5.2f}  k_RV {s:6.2f}+-{es:4.2f}  k_time {r.k:6.2f}+-{r.ek:4.2f}  barycentric check corr')
