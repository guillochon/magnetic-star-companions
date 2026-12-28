import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import numpy as np,pandas as pd,json
from multiprocessing import Pool
from clock import *
from ana import fit
R=pd.read_csv('dat/res2.csv',dtype={'tic':str}).set_index('tic'); DL=pd.read_csv('dat/dl2.csv',dtype={'target_name':str}); O=pd.read_csv('dat/g4orb.csv',dtype={'source_id':str})
def asas(tic):
    f=f'asas/{tic}.txt'
    if not os.path.exists(f): return None
    t=[];y=[]; off=0; cur=[]
    for l in open(f,errors='replace'):
        if l.startswith('#'):
            if cur: a=np.array(cur); t+=list(a[:,0]);y+=list(a[:,1]-np.median(a[:,1])); cur=[]
            continue
        p=l.split()
        if len(p)>=12 and p[11] in 'AB':
            try: v=float(p[3]); cur.append((float(p[0]),v)) if v<20 else None    # aperture 2 (MAG_1)
            except: pass
    if cur: a=np.array(cur); t+=list(a[:,0]);y+=list(a[:,1]-np.median(a[:,1]))
    t=np.array(t);y=np.array(y)
    if len(t)<80: return None
    g=abs(y)<5*1.4826*np.median(abs(y)); return t[g]+2450000-2457000+0.0008,-y[g]*0.921  # HJD_UTC->BJD_TDB ~ +65 s, mag->rel flux
def star(tic):
    P=R.loc[tic].P; t0=2500.; S=[]
    for u in DL[DL.target_name==tic].dataURL:
        f='tess/'+u.split('/')[-1]
        if not os.path.exists(f): continue
        r=load(f)
        if r is None: continue
        T_,Y_=binlc(*r[:2]); pl='QLP' if 'qlp' in f else ('S120' if 'tess-spoc' not in f else 'TSPOC')
        for i,(t,y) in enumerate(halves(T_,Y_) if P<4 else [(T_,Y_)]):
            if len(t)<200 or np.ptp(t)<max(6,1.3*P): continue
            b,C,s=seg(t,y,P,t0); S.append((t.mean(),b,C,pl,r[3],i))
    T=np.median([x[1] for x in S],0)
    for it in range(4):
        D=np.array([shift(x[1],x[2],T,0.) for x in S]); T=np.median([rot(x[1],-d[0])/d[2] for x,d in zip(S,D) if np.isfinite(d[0])],0)
    k=P*86400; df=pd.DataFrame(dict(t=[x[0] for x in S],oc=D[:,0]*k,e=D[:,1]*k,sc=D[:,2],pl=[x[3] for x in S],sec=[x[4] for x in S],h=[x[5] for x in S]))
    hh=[]
    for x in S:
        z=[]
        for j in (0,1):
            c=(x[1][2*j]+1j*x[1][2*j+1])/(T[2*j]+1j*T[2*j+1]); z.append(np.angle(c)/2/np.pi/(j+1)*k)
        hh.append(z)
    df['h1'],df['h2']=np.array(hh).T; df=df[(df.sc>.6)&(df.sc<1.6)]
    df.to_csv(f'dat/key_{tic}.csv',index=False)
    piv=df.pivot_table(index=['sec','h'],columns='pl',values='oc'); pd_={}
    if 'QLP' in piv and 'TSPOC' in piv: q=(piv.QLP-piv.TSPOC).dropna(); pd_=(len(q),q.mean(),q.std())
    m=df.groupby(['sec','h']).agg(t=('t','mean'),oc=('oc','median'),h1=('h1','median'),h2=('h2','median')).sort_values('t'); t=m.t.values;y=m.oc.values
    dy=np.diff(y)[np.diff(t)<20]; s=max(np.sqrt(np.mean(dy**2)/2) if len(dy) else 100,5); w=np.full(len(t),1/s)
    A=np.c_[np.ones_like(t),(t-2500)/1000]; c0,q0=fit(A,y,w); c2,q2=fit(np.c_[A,A[:,1]**2],y,w)
    out=dict(Name=R.loc[tic].Name,n=len(t),noise=s,chi_lin=q0/(len(t)-2),chi_quad=q2/(len(t)-3),pipe=tuple(np.round(pd_,1)),amp12=(R.loc[tic].amp,R.loc[tic].amp2) if 'amp2' in R else '',Pdot_s_yr=2*c2[2]/1e6*P*365.25)
    from scipy.stats import pearsonr
    A3=A; r=lambda v:v-A3@np.linalg.lstsq(A3,v,rcond=None)[0]; h2amp=np.hypot(T[2],T[3])/np.hypot(T[0],T[1]); out['h2/h1']=h2amp; out['corr12']=pearsonr(r(m.h1.values),r(m.h2.values))[0]; out['rms12']=(r(m.h1.values).std(),r(m.h2.values).std())
    ph=lambda c,tt:c[0]+c[1]*(tt-2500)/1000
    a=asas(tic)
    if a is not None:
        t,y=a; e=[]
        for q in np.array_split(np.argsort(t),3):
            q=np.sort(q); b,C,s_=seg(t[q],y[q],P,t0,poly=1,nh=2); tt=T[:4]; d=shift(b,C,tt); e.append((round(t[q].mean()),round(d[0]*k-ph(c0,t[q].mean())),round(d[1]*k),round(d[2],2)))
        out['asas']=e
    return out
if __name__=='__main__':
    ts=[x for x in DL.target_name.unique()]
    with Pool(6) as p: r=p.map(star,ts,chunksize=1)
    pd.set_option('display.width',300,'display.max_colwidth',120); print(pd.DataFrame(r).round(3).sort_values('chi_lin',ascending=False).to_string())
