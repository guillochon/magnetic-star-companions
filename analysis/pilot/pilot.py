import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import numpy as np,pandas as pd,glob,json,time
from multiprocessing import Pool
from clock import *
def star(a):
    tic,P0=a
    try:
        import collections
        dl=pd.read_csv('dat/dl.csv',dtype={'target_name':str}); fs=dl[dl.target_name==tic].dataURL
        S=[];t0=2500.
        for u in fs:
            f='tess/'+u.split('/')[-1]
            if not os.path.exists(f): continue
            r=load(f)
            if r is None: continue
            T_,Y_=binlc(*r[:2])
            segs=halves(T_,Y_) if P0<4 else [(T_,Y_)]
            for t,y in segs:
                if len(t)<200 or np.ptp(t)<max(6,1.3*P0): continue
                b,C,s=seg(t,y,P0,t0); S.append((t.mean(),b,C,s,r[2],r[3]))
        if len(S)<5: return None
        tm=np.array([x[0] for x in S]); c1=np.array([x[1][0]-1j*x[1][1] for x in S]); c2=np.array([x[1][2]-1j*x[1][3] for x in S])
        df=np.linspace(-2.5e-4,2.5e-4,8001)/P0
        # b phase relative to P0; true freq f0+df advances phase
        E=np.exp(-2j*np.pi*np.outer(df,tm-t0)); R=abs(E.conj()@c1)**2+abs((E.conj()**2)@c2)**2
        R/= (abs(c1).sum()**2+abs(c2).sum()**2); R2=abs(E@c1)**2+abs((E**2)@c2)**2; R2/=(abs(c1).sum()**2+abs(c2).sum()**2)
        if R2.max()>R.max(): R=R2
        i=R.argmax(); d0=df[i]; far=abs(df-d0)>1/ np.ptp(tm)/1.2; alias=R[far].max()/R[i] if far.any() else 0
        # refit all segments at the refined period (both signs, keep better)
        best=None
        for sg in (1,-1):
            P=1/(1/P0+sg*d0); SS=[]
            for u in fs:
                f='tess/'+u.split('/')[-1]
                if not os.path.exists(f): continue
                r=load(f)
                if r is None: continue
                T_,Y_=binlc(*r[:2])
                for t,y in (halves(T_,Y_) if P0<4 else [(T_,Y_)]):
                    if len(t)<200 or np.ptp(t)<max(6,1.3*P0): continue
                    b,C,s=seg(t,y,P,t0); SS.append((t.mean(),b,C,s,r[2],r[3]))
            B=np.array([x[1] for x in SS]); coh=np.linalg.norm(B.mean(0))/np.mean(np.linalg.norm(B,axis=1))
            if best is None or coh>best[0]: best=(coh,P,SS)
        coh,P,S=best; T=np.median([x[1] for x in S],0)
        for it in range(4):
            D=np.array([shift(x[1],x[2],T,0.) for x in S]); g=np.isfinite(D[:,0])&(D[:,2]>.3)&(D[:,2]<3)
            if g.sum()<4: return None
            T=np.median([rot(x[1],-d[0])/d[2] for x,d,k in zip(S,D,g) if k],0)
        return dict(tic=tic,P=P,coh=coh,alias=float(alias),amp=float(np.hypot(T[0],T[1])*1e3),amp2=float(np.hypot(T[2],T[3])*1e3),t=[x[0] for x in S],oc=list(D[:,0]),e=list(D[:,1]),sc=list(D[:,2]),src=[x[4] for x in S],sec=[int(x[5]) for x in S],noise=float(np.median([x[3] for x in S])*1e3))
    except Exception as ex: return dict(tic=tic,err=repr(ex))
if __name__=='__main__':
    d=pd.read_csv('dat/targets.csv',dtype={'TIC':str}); dl=pd.read_csv('dat/dl.csv',dtype={'target_name':str})
    d=d[d.TIC.isin(dl.target_name)].drop_duplicates('TIC'); t=time.time()
    with Pool(6) as p: r=p.map(star,list(zip(d.TIC,d.Period)),chunksize=4)
    ok=[x for x in r if x and 'err' not in x]; print('stars',len(d),'measured',len(ok),'none',sum(x is None for x in r),'err',[x for x in r if x and 'err' in x][:4],time.time()-t)
    json.dump(ok,open('dat/oc.json','w'),default=float)
