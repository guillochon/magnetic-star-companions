"""Pre-registered comparison of rotation timing with Gaia DR4 orbits (see PREREGISTRATION.md)."""
import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import os,numpy as np,pandas as pd
from scipy.stats import chi2 as X2
from multiprocessing import Pool
S=pd.read_csv('v2/stars.csv',dtype=str).set_index('TIC'); SRC=pd.read_csv('v2/src.csv',dtype={'source_id':str}).set_index('source_id')
O=pd.read_csv('v2/orb.csv',dtype={'source_id':str}); AC=pd.read_csv('v2/acc.csv',dtype={'source_id':str}); SEEN=set(open('v2/seen.txt').read().split()); AU=499.004784
def sectors(tic):
    d=pd.read_csv(f'v2/toc/{tic}.csv'); d=d[(d.sc>.6)&(d.sc<1.6)&d.src.isin(['P','Q'])]
    if len(d)==0: return None
    hp=d.pivot_table(index=['sec','src'],columns='half',values='oc'); hd=(hp[0]-hp[1]).abs().dropna()/2 if {0,1}<=set(hp.columns) else pd.Series(dtype=float)
    g=d.groupby(['sec','src']).agg(t=('t','mean'),oc=('oc','mean'),e=('e','mean'),n=('e','size')).reset_index(); g['e']/=np.sqrt(g.n)
    p=g.pivot(index='sec',columns='src',values='oc')
    if {'P','Q'}<=set(p.columns):
        q=(p.P-p.Q).dropna(); m=1.4826*np.median(abs(q-q.median())) if len(q)>=4 else np.inf; bad=q.index[abs(q-q.median())>5*m]; g=g[~g.sec.isin(bad)]
    m=g.groupby('sec').agg(t=('t','mean'),oc=('oc','mean'),e=('e','mean')); fl=hd.median() if len(hd) else 0
    return m.t.values,m.oc.values,np.maximum(m.e.values,fl),d.P.iloc[0],m.index.values
def kep(t,P,e,tp,om):
    """tp, om may be arrays (n_draw); returns n_draw x n_t unit curves (1-e^2)/(1+e cos nu) sin(nu+om)"""
    tp=np.atleast_1d(tp)[:,None]; om=np.atleast_1d(om)[:,None]; M=2*np.pi*(((t[None]-tp)/P)%1); E=M+e*np.sin(M)
    for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return (1-e*e)/(1+e*np.cos(nu))*np.sin(nu+om)
def orbit(sid,Prot):
    o=O[(O.source_id==sid)&(O.period>15)&(O.period<3500)&O.solution_type.isin(['AstroSpectroSB1','Orbital','SB1','SB2'])].copy()
    sb=o.solution_type.isin(['SB1','SB2']); near=(abs(o.period/Prot-1)<.05)|(abs(o.period/2/Prot-1)<.05); o=o[~(sb&near)]
    if len(o)==0: return None
    o['r']=o.solution_type.map({'AstroSpectroSB1':0,'Orbital':1,'SB1':2,'SB2':3}); q=o.sort_values('r').iloc[0]
    if q.solution_type in('SB1','SB2'): amp=q.semi_amplitude_primary*q.period*86400*np.sqrt(1-q.eccentricity**2)/2/np.pi/299792.458
    else: amp=q.semi_major_axis/q.parallax*AU*np.sin(np.radians(q.inclination))
    return dict(type=q.solution_type,Porb=q.period,ecc=q.eccentricity,tp=q.t_periastron+936.875,om=np.radians(q.arg_periastron),pred=amp,signed=q.solution_type!='Orbital',sig=q.significance,plx=q.parallax,inc=q.inclination,a0=q.semi_major_axis,a0_err=q.semi_major_axis_error)
def proj(A,w,H):
    """remove linear terms from weighted curves"""
    Q,_=np.linalg.qr(A*w[:,None]); H=H*w; return H-(H@Q)@Q.T
def test(tic,quad=False,N=20000,seed=0):
    s=S.loc[tic]; r=sectors(tic); 
    if r is None: return None
    t,y,e,P,sec=r; o=orbit(s.gaia2,P); out=dict(tic=tic,Name=s.Name,seen=tic in SEEN,n=len(t),Prot=P,med_err=np.median(e) if len(t) else np.nan)
    if o is None or len(t)<6: return dict(out,**(o or {}),elig=False)
    w=1/e; x=(t-2500)/1000; A=np.c_[np.ones_like(t),x]+0.
    if quad: A=np.c_[A,x**2]
    yy=proj(A,w,y[None])[0]; h=proj(A,w,o['pred']*kep(t,o['Porb'],o['ecc'],o['tp'],o['om']))[0]; ek=1/np.sqrt(h@h); k=(h@yy)/(h@h); c0=yy@yy; dof=len(t)-A.shape[1]
    gain=lambda k_,hh:np.where((k_>0)|(not o['signed']),k_**2*hh,0.)
    g=float(gain(k,h@h)); rng=np.random.default_rng(int(tic)%2**31+seed); H=proj(A,w,o['pred']*kep(t,o['Porb'],o['ecc'],rng.random(N)*o['Porb'],rng.random(N)*2*np.pi)); hh=(H**2).sum(1); kk=(H@yy)/hh; G=gain(kk,hh)
    return dict(out,**o,elig=bool(ek<=.5),k=k,ek=ek,chi0=c0/dof,chi1=(c0-g)/max(1,dof-1),p=(np.sum(G>=g)+1)/(N+1))
def fisher(p): p=np.asarray(p,float); return X2.sf(-2*np.log(p).sum(),2*len(p)) if len(p) else np.nan
if __name__=='__main__':
    l=[f[:-4] for f in os.listdir('v2/toc')]
    with Pool(5) as q: R=pd.DataFrame([r for r in q.map(test,l,chunksize=4) if r])
    R=R[R.Porb.notna()]; R.to_csv('v2/blind.csv',index=False); E=R[R.elig].sort_values('p')
    print('stars timed with an accepted orbit',len(R),'eligible',len(E),'holdout eligible',(~E.seen).sum())
    pd.set_option('display.width',250); print(E[['Name','seen','type','Prot','Porb','n','med_err','pred','k','ek','chi0','chi1','p']].round(4).to_string())
    for nm,m in (('all',E),('all minus HD 63728',E[E.Name!='HD 63728']),('seen',E[E.seen]),('holdout',E[~E.seen])): print(f'{nm:20s} n={len(m):3d} Fisher p={fisher(m.p):.3g}  p<0.05: {(m.p<.05).sum()}')
