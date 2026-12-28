import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import numpy as np,pandas as pd
from multiprocessing import Pool
from ana import fit
R=pd.read_csv('dat/res2.csv',dtype={'tic':str,'sid':str}).set_index('Name'); O=pd.read_csv('dat/g4orb.csv',dtype={'source_id':str})
def shape(t,p,ec,tp,om):
    M=2*np.pi*(((t-tp)/p)%1);E=M+ec*np.sin(M)
    for k in range(60):E=E-(E-ec*np.sin(E)-M)/(1-ec*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+ec)*np.sin(E/2),np.sqrt(1-ec)*np.cos(E/2)); return (1-ec**2)/(1+ec*np.cos(nu))*np.sin(nu+om)
def data(n):
    k=pd.read_csv(f'dat/key_{R.loc[n].tic}.csv'); m=k.groupby('sec').agg(t=('t','mean'),oc=('oc','median'),e=('e','median'),sd=('oc','std'),n=('oc','size')); t=m.t.values;y=m.oc.values
    s=max(np.nanmedian(m.sd)/np.sqrt(2),20); return t,y,np.full(len(t),s)
def one(n):
    r=R.loc[n]; t,y,s=data(n); w=1/s; A=np.c_[np.ones_like(t),(t-2500)/1000]; c0,q0=fit(A,y,w); o=dict(Name=n,nsec=len(t),sig=s[0],chi0=q0/(len(t)-2)); rng=np.random.default_rng(2)
    q=O[(O.source_id==str(r.sid))&(O.semi_major_axis>0)]
    if len(q):
        q=q.iloc[0]; a=q.semi_major_axis/q.parallax*499.005; As=a*np.sin(np.radians(q.inclination)); g=(q.period,q.eccentricity,q.t_periastron+936.875,np.radians(q.arg_periastron))
        def f(h): B=np.c_[A,As*h]; c,q1=fit(B,y,w); er=np.sqrt(np.linalg.inv((B*w[:,None]).T@(B*w[:,None]))[2,2]*max(1,q1/max(1,len(t)-3))); return c[2],er,q1
        c,er,q1=f(shape(t,*g)); nul=np.array([f(shape(t,g[0],g[1],g[2]+rng.random()*g[0],rng.random()*2*np.pi))[2] for k in range(2000)])
        o.update(Porb=g[0],pred=As,scale=c,err=er,chi1=q1/max(1,len(t)-3),p_phase=np.mean(nul<=q1))
        M1=2.5; 
    if len(t)>=7:
        def sc(yy):
            b=(1e99,0,0)
            for p in np.geomspace(80,6000,500):
                B=np.c_[A,np.cos(2*np.pi*t/p),np.sin(2*np.pi*t/p)]; c,qq=fit(B,yy,w)
                if qq<b[0] and np.hypot(*c[2:])<5*np.ptp(yy): b=(qq,p,np.hypot(*c[2:]))
            return b
        b=sc(y); rr=y-A@c0; nn=[sc(A@c0+rng.permutation(rr))[0] for k in range(60)]; o.update(Pfree=b[1],Afree=b[2],chiF=b[0]/max(1,len(t)-5),fapF=(np.sum(np.array(nn)<=b[0])+1)/61)
    return o
if __name__=='__main__':
    N=['HD 210071','HD 162727','HD 102454','HD 189919','HD 63728','HD 81141','HD 213871','HD 38979','HD 152771','HD 135480','HD 63204','HD 64369','HD 68476','HD 131505A','HD 61622','HD 39865','HD 180582']
    with Pool(6) as p: r=pd.DataFrame(p.map(one,N,chunksize=1))
    print(r.round(2).to_string())
    for n in ('HD 210071','HD 162727','HD 64369','HD 68476'): t,y,s=data(n); print(n,[(round(a),round(b)) for a,b in zip(t,y)])
    # Gaia check on drift stars: if light-travel, LOS acceleration = c Pdot/P
    pd_={'HD 37808':-.964,'HD 183142':-.143,'HD 68555':1.224,'HD 196270':-.278,'CD-44 3656':-.145,'HD 63204':3.745,'HD 38979':4.508,'HD 61622':.051,'HD 39865':-.138}
    for n,v in pd_.items():
        x=R.loc[n]; f=v/(x.P*86400); a=f*299792.458; print(f"{n:11s} P={x.P:.4f} Pdot={v:+.3f} s/yr  Pdot/P={f:+.2e}/yr -> LOS accel {a:+.2f} km/s/yr = {abs(a)/4.74047*x.parallax:.2f} mas/yr2 if similar on sky; RUWE {x.ruwe:.2f} NSS orb '{x.orb}' acc '{x.acc}' Gaia RV err {x.radial_velocity_error}")
