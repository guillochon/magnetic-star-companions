"""Per-sector rotation timing from the binned light curves. Writes v2/toc/<tic>.csv ; no orbit information is used."""
import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import os,sys
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
sys.path.insert(0,'.')
import numpy as np,pandas as pd,time
from multiprocessing import Pool
from clock import halves,seg,rot,shift
os.makedirs('v2/toc',exist_ok=True); S=pd.read_csv('v2/stars.csv',dtype=str).set_index('TIC')
def star(tic):
  try:
    P0=float(S.loc[tic].Period); z=np.load(f'v2/lc2/{tic}.npz'); t0=2500.
    def segs(P,which=('S','Q','U')):
        out=[]
        for k in z.files:
            if k[0] not in which: continue
            a=z[k]; srcs=[('P',a[0],a[1]),('A',a[0],a[2])] if k[0]=='S' else [('Q',a[0],a[1])]
            for nm,t,y in srcs:
                for i,(tt,yy) in enumerate(halves(t,y) if P0<4 else [(t,y)]):
                    if len(tt)<200 or np.ptp(tt)<max(6,1.3*P0): continue
                    b,C,s=seg(tt,yy,P,t0); out.append((int(k[1:]),i,nm,tt.mean(),b,C,s))
        return out
    A=segs(P0); 
    if len({x[0] for x in A})<4: return tic,'few'
    tm=np.array([x[3] for x in A]); c1=np.array([x[4][0]-1j*x[4][1] for x in A]); c2=np.array([x[4][2]-1j*x[4][3] for x in A])
    n1=np.median(abs(c1)); c1=c1/np.maximum(abs(c1),n1); c2=c2/max(np.median(abs(c2)),n1)          # bounded weights
    e=float(3e-4); df=np.linspace(-e,e,12001)/P0; E=np.exp(2j*np.pi*np.outer(df,tm-t0)); R=abs(E@c1)**2+abs(E**2@c2)**2; Rm=abs(E.conj()@c1)**2+abs(E.conj()**2@c2)**2
    if Rm.max()>R.max(): R=Rm
    d0=df[R.argmax()]; best=None
    for sg in (1,-1):
        X=segs(1/(1/P0+sg*d0)); B=np.array([x[4] for x in X]); coh=np.linalg.norm(np.median(B,0))/np.median(np.linalg.norm(B,axis=1))
        if best is None or coh>best[0]: best=(coh,1/(1/P0+sg*d0),X)
    coh,P,X=best; T=np.median([x[4] for x in X],0)
    for it in range(4):
        D=np.array([shift(x[4],x[5],T,0.) for x in X]); g=np.isfinite(D[:,0])&(D[:,2]>.5)&(D[:,2]<2)
        if g.sum()<4: return tic,'incoherent'
        T=np.median([rot(x[4],-d[0])/d[2] for x,d,k in zip(X,D,g) if k],0)
    k=P*86400; h=[]
    for x in X: h.append([np.angle((x[4][2*j]+1j*x[4][2*j+1])/(T[2*j]+1j*T[2*j+1]))/2/np.pi/(j+1)*k for j in (0,1)])
    h=np.array(h)
    pd.DataFrame(dict(sec=[x[0] for x in X],half=[x[1] for x in X],src=[x[2] for x in X],t=tm if len(tm)==len(X) else [x[3] for x in X],oc=D[:,0]*k,e=D[:,1]*k,sc=D[:,2],h1=h[:,0],h2=h[:,1],P=P,A1=np.hypot(T[0],T[1]),A2=np.hypot(T[2],T[3]),coh=coh)).to_csv(f'v2/toc/{tic}.csv',index=False); return tic,'ok'
  except Exception as ex: return tic,repr(ex)[:80]
if __name__=='__main__':
    t=time.time(); l=[f[:-4] for f in os.listdir('v2/lc2') if not os.path.exists(f'v2/toc/{f[:-4]}.csv')]
    with Pool(5) as p: r=p.map(star,l,chunksize=2)
    print(len(l),pd.Series([x[1] for x in r]).value_counts().to_dict(),time.time()-t)
