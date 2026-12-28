import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import json,numpy as np,pandas as pd
from multiprocessing import Pool
def prep(x):
    t=np.array(x['t']);P=x['P']*86400;oc=np.array(x['oc'])*P;e=np.array(x['e'])*P;sc=np.array(x['sc'])
    g=np.isfinite(oc)&(sc>.6)&(sc<1.6)&(e<0.05*P); 
    return t[g],oc[g],e[g],P,x
def fit(A,y,w): c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; return c,np.sum(((y-A@c)*w)**2)
Fr=1/np.geomspace(60,3500,900)
def scan(t,y,w,quad=False):
    A=np.c_[np.ones_like(t),(t-2500)/1000]
    if quad: A=np.c_[A,A[:,1]**2]
    _,q0=fit(A,y,w); b=(1e99,0,0)
    for f in Fr:
        a=2*np.pi*f*t; c,q=fit(np.c_[A,np.cos(a),np.sin(a)],y,w)
        am=np.hypot(*c[-2:])
        if q<b[0] and am<4*np.ptp(y): b=(q,1/f,am)
    return q0,b
def one(x):
    t,y,e,P,x=prep(x)
    if len(t)<6: return None
    A=np.c_[np.ones_like(t),(t-2500)/1000]
    # noise: rms differences of neighbouring segments <40 d apart (half sectors / consecutive sectors)
    dt=np.diff(t); m=dt<40; loc=np.sqrt(np.mean(np.diff(y)[m]**2)/2) if m.sum()>=2 else np.nan
    s=np.nanmax([loc,np.median(e)*.5,1]); w=1/np.full(len(t),s)
    c,q0=fit(A,y,w); r=y-A@c; q2=fit(np.c_[A,A[:,1]**2],y,w); Z=dict(tic=x['tic'],n=len(t),P=x['P'],amp=x['amp'],coh=x['coh'],alias=x['alias'],e_med=np.median(e),loc=loc,rms=r.std()*np.sqrt(len(t)/(len(t)-2)),chi2r=q0/(len(t)-2),dq=(q0-q2[1]),quad=q2[0][2],span=np.ptp(t))
    if len(t)>=9:
        q,b=scan(t,y,w); F=(q-b[0])/3/(max(b[0],1e-9)/(len(t)-5)); rng=np.random.default_rng(1); n=0;N=60
        for k in range(N):
            yy=A@c+rng.permutation(r); qq,bb=scan(t,yy,w); n+=((qq-bb[0])/3/(max(bb[0],1e-9)/(len(t)-5)))>=F
        Z.update(F=F,Pb=b[1],Ab=b[2],fap=(n+1)/(N+1),resid=np.sqrt(b[0]/(len(t)-5))*s)
    return Z
if __name__=='__main__':
    X=json.load(open('dat/oc.json'))
    with Pool(6) as p: r=[z for z in p.map(one,X,chunksize=4) if z]
    r=pd.DataFrame(r); d=pd.read_csv('dat/targets.csv',dtype={'TIC':str,'gaia2':str}).drop_duplicates('TIC').rename(columns={'TIC':'tic','P':'Pc'})
    r=r.merge(d[['tic','Name','Vmagmin','gaia2']],on='tic'); r.to_csv('dat/res.csv',index=False)
    r['relrms']=r.rms/(r.P*86400)
    print(len(r)); print(r[['n','e_med','loc','rms','chi2r','relrms','coh','alias','amp','span']].describe(percentiles=[.1,.25,.5,.75,.9]).T.to_string())
