"""Post hoc sensitivity of the preregistered result."""
import sys;sys.path.insert(0,'v2')
import blindv as B, numpy as np,pandas as pd
from multiprocessing import Pool
V={'as registered':lambda d:d[d.src.isin(['P','Q'])],'SPOC PDCSAP only':lambda d:d[d.src=='P'],'QLP only':lambda d:d[d.src=='Q'],'SPOC SAP only':lambda d:d[d.src=='A'],'no QLP-only sectors 87-99':lambda d:d[d.src.isin(['P','Q'])&(d.sec<87)],
 'first harmonic only':lambda d:d[d.src.isin(['P','Q'])].assign(oc=lambda x:x.h1),'second harmonic only':lambda d:d[d.src.isin(['P','Q'])].assign(oc=lambda x:x.h2)}
def f(a):
    nm,t,q=a; B.FILT=lambda d:V[nm](d[(d.sc>.6)&(d.sc<1.6)])
    try: r=B.test(t,quad=q,N=20000)
    except Exception: return nm,q,t,None
    return nm,q,t,r
if __name__=='__main__':
    T=pd.read_csv('v2/blind.csv',dtype={'tic':str}); T=T[T.n>=4]; J=[(n,t,False) for n in V for t in T.tic]+[('as registered',t,True) for t in T.tic]
    with Pool(5) as p: Z=p.map(f,J,chunksize=10)
    out=[]
    for n,q in [(n,False) for n in V]+[('as registered',True)]:
        R=pd.DataFrame([z[3] for z in Z if z[0]==n and z[1]==q and z[3]]); E=R[R.elig==True]; g=E[~E.seen]; h=E[E.Name!='HD 63728']; out.append(dict(variant=n+(' + quadratic' if q else ''),n=len(E),p_all=B.fisher(E.p),p_no63728=B.fisher(h.p),n_hold=len(g),p_hold=B.fisher(g.p),med_abs_k=E.k.abs().median()))
    D=pd.DataFrame(out); D.to_csv('v2/robust.csv',index=False); print(D.to_string(float_format=lambda v:f'{v:.3g}'))
