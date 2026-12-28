import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.optimize import least_squares
from final import *
def g(n):
    return one(n)
def hd(n='HD 64369'):
    t,y,s=data(n); s=np.full(len(t),20.); A=lambda p:p[0]+p[1]*(t-2650)/1000
    res=[]
    for P0 in np.geomspace(1500,9000,14):
        for e0 in (.1,.5):
            for w0 in (0,1.6,3.1,4.7):
                try: r=least_squares(lambda p:(y-A(p)-p[6]*shape(t,p[2],p[3],p[4],p[5]))/s,[0,0,P0,e0,2000,w0,300],bounds=([-1e5,-1e5,1000,0,-20000,-10,0],[1e5,1e5,20000,.9,20000,15,20000]),x_scale=[50,50,300,.1,200,.3,100],max_nfev=150)
                except Exception: continue
                res.append((2*r.cost,*r.x))
    res=pd.DataFrame(res,columns='chi2 c0 c1 P e Tp w As'.split()).sort_values('chi2'); return res,len(t)
if __name__=='__main__':
    N=['HD 210071','HD 162727','HD 102454','HD 189919','HD 63728','HD 81141','HD 213871','HD 38979','HD 152771','HD 135480','HD 63204']
    with Pool(6) as p: r=pd.DataFrame(p.map(g,N,chunksize=1))
    print(r.round(3).to_string())
    k,n=hd(); print('HD 64369 n',n); print(k.head(5).round(2).to_string()); q=k[k.chi2<k.chi2.min()*(1+4/(n-7))+4]; q=q.assign(fm=(q.As/499.005)**3/(q.P/365.25)**2); print('~2sig range P',q.P.min(),q.P.max(),'As',q.As.min(),q.As.max(),'f(m)',q.fm.min(),q.fm.max())
    for M1 in (2.5,3.5):
        for fm in (q.fm.min(),q.fm.iloc[0],q.fm.max()):
            m=np.linspace(.01,30,30000); print(M1,round(fm,5),'M2min',round(m[np.argmin(abs(m**3/(M1+m)**2-fm))],2))
