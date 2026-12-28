"""Fit DR4 epoch astrometry (along-scan), alone or with rotation timing. Validated on stars with DR4 orbits."""
import sys;sys.path.insert(0,'v2')
from blind import *
from scipy.optimize import least_squares
def arr(s): return np.array([np.nan if x.strip() in('','None','null','NaN') else float(x) for x in str(s).strip('()"').split(',')])
def epa(sid):
    d=pd.read_csv(f'v2/ep/{sid}_EPOCH_ASTROMETRY'); rows=[]
    for _,r in d.iterrows():
        y=arr(r.centroid_pos_al); e=arr(r.centroid_pos_error_al); u=np.array([x.strip().lower() in('true','1','t') for x in str(r.used_by_agis_al).strip('()"').split(',')]); th=np.radians(arr(r.scan_pos_angle)); cf=arr(r.colour_factor_al); t=arr(r.obs_time_tcb)/86400e9+(r.obs_time_bary_corr/86400e9)+2455197.5-2457000
        g=np.isfinite(y)&np.isfinite(e)&(u if len(u)==len(y) else True)&np.isfinite(t)&np.isfinite(th)
        if g.sum()<2: continue
        w=1/e[g]**2; m=np.median(y[g]); k=abs(y[g]-m)<5*max(1.4826*np.median(abs(y[g]-m)),np.median(e[g])); w=w[k]
        q=lambda v:(np.broadcast_to(v,len(y))[g][k]*w).sum()/w.sum(); rows.append((q(t),q(y),1/np.sqrt(w.sum()),q(np.sin(th)),q(np.cos(th)),r.parallax_factor_al,q(cf),g.sum()))
    return np.array(rows).T
def lin(t,s,c,pf,cf):
    T=(t-936.875)/365.25; return np.c_[s,c,s*T,c*T,pf,cf]
def ell(t,P,e,tp):
    M=2*np.pi*(((t-tp)/P)%1); E=M+e*np.sin(M)
    for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
def solve(A,y,w): 
    c,_,_,_=np.linalg.lstsq(A*w[:,None],y*w,rcond=None); return c,(y-A@c)*w
def camp(A,B,F,G):
    u=(A*A+B*B+F*F+G*G)/2; v=A*G-B*F; a=np.sqrt(u+np.sqrt(max(0,(u+v)*(u-v)))); i=np.degrees(np.arccos(np.clip(v/a**2,-1,1))); s=np.arctan2(B-F,A+G); d=np.arctan2(-B-F,A-G); return a,i,((s+d)/2)%(2*np.pi),((s-d)/2)%(2*np.pi)
def fitast(sid,p0,free=True,jit=None):
    t,y,e,s,c,pf,cf,n=epa(sid); L=lin(t,s,c,pf,cf); jit=jit or 0.
    for it in range(4):
        w=1/np.hypot(e,jit)
        def f(p,full=False):
            X,Y=ell(t,np.exp(p[0]),.97/(1+np.exp(-p[1])),p[2]); D=np.c_[L,X*c,X*s,Y*c,Y*s]; co,r=solve(D,y,w); return (co,r) if full else r
        q=least_squares(f,p0,loss='soft_l1'); co,r=f(q.x,True); rms=1.4826*np.median(abs(r)); 
        if rms>1.05: jit=np.hypot(jit,np.median(e)*np.sqrt(max(0,rms**2-1)))
        p0=q.x
    a,i,om,Om=camp(*[co[k] for k in(6,7,8,9)]); _,r0=solve(L,y,w); return dict(n=len(t),P=np.exp(q.x[0]),e=.97/(1+np.exp(-q.x[1])),tp=q.x[2],a0=a,inc=i,om=om,plx=co[4],jit=jit,med_e=np.median(e),chi_orb=(r**2).sum(),chi_lin=(r0**2).sum())
if __name__=='__main__':
    for nm in ('HD 213871','HD 63728','J192135.14+440302.4','HD 210071','HD 80485'):
        tic=S.index[S.Name==nm][0]; sid=S.loc[tic].gaia2; o=orbit(sid,1.); 
        if not os.path.exists(f'v2/ep/{sid}_EPOCH_ASTROMETRY'): continue
        r=fitast(sid,[np.log(o['Porb']*1.05),np.log(max(.05,o['ecc'])/(.97-max(.05,o['ecc']))),o['tp']+.03*o['Porb']]); print(nm,'DR4: P %.1f e %.3f a0 %.3f i %.1f plx %.3f'%(o['Porb'],o['ecc'],o['a0'],o['inc'],o['plx']),'\n   mine',{k:round(float(v),3) for k,v in r.items()})
