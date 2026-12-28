import numpy as np,warnings
from astropy.io import fits
from scipy.optimize import least_squares
warnings.filterwarnings('ignore')
NH=4
def load(f):
    with fits.open(f) as h:
        d=h[1].data; t=np.array(d['TIME'],float); n=d.names
        if 'KSPSAP_FLUX' in n or 'qlp' in f: y=np.array(d['SAP_FLUX'],float); src='QLP'
        else: y=np.array(d['PDCSAP_FLUX'],float); src='SPOC'
        q=np.array(d['QUALITY'],int); sec=h[0].header.get('SECTOR',h[1].header.get('SECTOR',-1))
    ok=np.isfinite(t)&np.isfinite(y)&((q&(~4096 if src=='QLP' else ~0))==0)&(y>0)
    t,y=t[ok],y[ok]
    if len(t)<100: return None
    m=np.median(y); return t,y/m-1,src,sec
def binlc(t,y,w=1/48.):   # 30 min bins
    k=np.floor(t/w).astype(int); u,i,c=np.unique(k,return_inverse=True,return_counts=True)
    T=np.bincount(i,t)/c; Y=np.bincount(i,y)/c; return T,Y
def halves(t,y):
    g=np.where(np.diff(t)>0.4)[0]; mid=(t[0]+t[-1])/2
    s=g[np.argmin(abs(t[g]-mid))]+1 if len(g) and min(abs(t[g]-mid))<5 else np.searchsorted(t,mid)
    return [(t[:s],y[:s]),(t[s:],y[s:])]
def seg(t,y,P,t0,poly=2,nh=NH):
    """complex harmonic amplitudes relative to phase (t-t0)/P with polynomial trend; covariance scaled by red noise"""
    x=(t-t.mean())/(np.ptp(t)/2); ph=2*np.pi*(t-t0)/P
    M=np.column_stack([x**i for i in range(poly+1)]+[f(k*ph) for k in range(1,nh+1) for f in (np.cos,np.sin)])
    w=np.ones(len(t),bool)
    for _ in range(4):
        c,*_=np.linalg.lstsq(M[w],y[w],rcond=None); r=y-M@c; s=1.4826*np.median(abs(r[w]-np.median(r[w]))); n=abs(r)<4*s
        if (n==w).all(): break
        w=n
    r=r[w]; s2=r.var()
    a=np.array([np.mean(r[:-l]*r[l:]) for l in range(1,min(24,len(r)//4))])/s2   # up to 12 h
    f=1+2*np.sum(np.clip(a,0,None)*(np.cumprod(a>0)>0)); C=np.linalg.inv(M[w].T@M[w])*s2*f
    b=c[poly+1:]; return b,C[poly+1:,poly+1:],np.sqrt(s2)
def rot(b,d):  # template delayed by d (cycles)
    o=np.empty_like(b)
    for k in range(1,len(b)//2+1):
        a,s=b[2*k-2],b[2*k-1]; q=2*np.pi*k*d; o[2*k-2]=a*np.cos(q)-s*np.sin(q); o[2*k-1]=a*np.sin(q)+s*np.cos(q)
    return o
def shift(b,C,T,x0=None):
    L=np.linalg.cholesky(np.linalg.inv(C+np.eye(len(b))*(0.001*np.abs(T).max())**2))
    best=None
    for d0 in ([x0] if x0 is not None else np.arange(0,1,.1)):
        r=least_squares(lambda p:L.T@(b-p[1]*rot(T,p[0])),[d0,1.])
        if r.x[1]>0 and (best is None or r.cost<best.cost): best=r
    if best is None: return np.nan,np.nan,np.nan
    cov=np.linalg.inv(best.jac.T@best.jac); return (best.x[0]+.5)%1-.5,np.sqrt(cov[0,0]),best.x[1]
