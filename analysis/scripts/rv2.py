"""Fast velocities: leave-one-out mean template, linear shift fit, iterated (no self-bias). Positive control: DR4 spectroscopic binaries."""
import sys;sys.path.insert(0,'v2')
from rv import *
from io import StringIO
def load2(sid):
    f=f'v2/ep/{sid}.npz'
    if not os.path.exists(f): t,W,F,E=load(sid); np.savez_compressed(f,t=t,W=W,F=F.astype('f4'),E=E.astype('f4'))
    z=np.load(f); return z['t'],z['W'],z['F'].astype(float),z['E'].astype(float)
def rvl(sid,wr=(847.2,868.8)):
    t,W,F,E=load2(sid); ok=np.isfinite(F).mean(1)>.85; t,F,E=t[ok],F[ok],E[ok]; o=np.argsort(t); t,F,E=t[o],F[o],E[o]; L=np.log(W); n=len(t)
    u=np.arange(np.log(wr[0]),np.log(wr[1]),3e-5); x=(u-u.mean())/np.ptp(u)*2; X=[np.interp(u+0*u,L[np.isfinite(f)],f[np.isfinite(f)]) for f in F]; v=np.zeros(n); ev=np.ones(n)
    G=lambda vi,f:np.interp(u+vi/C,L[np.isfinite(f)],f[np.isfinite(f)])
    for k in range(12):
        A=np.array([G(vi,f) for vi,f in zip(v,F)]); e=np.array([np.nanmedian(q) for q in E]); tot=A.sum(0)
        dv=np.zeros(n)
        for i in range(n):
            m=(tot-A[i])/(n-1); g=np.gradient(m,u); g=np.convolve(g,np.ones(9)/9,'same'); D=np.c_[g/C,np.ones_like(x),x,x**2,m]; c,_,_,_=np.linalg.lstsq(D,A[i],rcond=None); r=A[i]-D@c; dv[i]=np.clip(c[0],-40,40); ev[i]=np.sqrt(np.linalg.inv(D.T@D)[0,0]*r.var()*3)
        v-=dv; v-=np.median(v)
        if abs(dv-np.median(dv)).max()<.05: break
    return t,v,ev
def work(sid):
    try: return sid,rvl(sid),rvl(sid,(847.2,857.5)),rvl(sid,(857.5,868.8))
    except Exception as ex: return sid,None,None,repr(ex)[:70]
def sborb(sid):
    o=O[(O.source_id==sid)&O.solution_type.isin(['SB1','AstroSpectroSB1'])].sort_values('significance').iloc[-1]
    return dict(Porb=o.period,ecc=o.eccentricity,tp=o.t_periastron+936.875,om=np.radians(o.arg_periastron),pred=o.semi_amplitude_primary*o.period*86400*np.sqrt(1-o.eccentricity**2)/2/np.pi/C)
if __name__=='__main__':
    src=pd.read_csv('v2/src.csv',dtype={'source_id':str}).set_index('source_id'); R=pd.read_csv('v2/blind.csv',dtype={'tic':str}); R=R[R.elig]; R['sid']=[S.loc[t].gaia2 for t in R.tic]; R=R.set_index('sid')
    have=lambda s:all(os.path.exists(f'v2/ep/{s}_{q}') for q in('EPOCH_SPECTRUM_RVS','EPOCH_PHOTOMETRY'))
    ids=[s for s in list(R.index)+open('v2/pc.txt').read().split() if have(s)]
    with Pool(5) as q: Z=q.map(work,ids,chunksize=1)
    out=[]
    for sid,a,b,c in Z:
        if a is None: print(sid,c); continue
        ctl=sid not in R.index or sid in sys.argv; Pr=float(S[S.gaia2==sid].Period.iloc[0]); o=sborb(sid) if ctl else orbit(sid,Pr); k=[fitrv(*w,o,Pr) for w in (a,b,c)]; nm=S[S.gaia2==sid].Name.iloc[0]
        r=dict(Name=nm,ctl=ctl,G=round(src.phot_g_mean_mag[sid],1),n=len(a[0]),ev=np.median(a[2]),sd=a[1].std(),Kpred=k[0][2],k_RV=k[0][0],e=k[0][1],k_blue=k[1][0],k_red=k[2][0],k_time=np.nan if ctl else R.k[sid],e_time=np.nan if ctl else R.ek[sid]); out.append(r)
    D=pd.DataFrame(out); D.to_csv('v2/krv.csv',index=False); pd.set_option('display.width',220); print(D.round(2).to_string())
