import sys;sys.path.insert(0,'v2')
from rv import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=pd.read_csv('v2/blind.csv',dtype={'tic':str}); R=R[R.elig]; R['sid']=[S.loc[t].gaia2 for t in R.tic]
L=[r for _,r in R.iterrows() if r.Name in('J192135.14+440302.4','J191430.53+402714.1','TYC 3161-135-1','HD 151199')]
fig,ax=plt.subplots(len(L),1,figsize=(15,14))
for a,r in zip(ax,L):
    t,W,F,E=load(r.sid); ok=np.isfinite(F).mean(1)>.85; t,F=t[ok],F[ok]; o=orbit(r.sid,r.Prot); z=lambda T_:o['pred']/AU*kep(T_,o['Porb'],o['ecc'],o['tp'],o['om'])[0]; m=(z(t+1)-z(t-1))/2*149597870.7/86400*np.sign(r.k)
    m-=np.median(m); i=np.argsort(m); n=len(t)//3; lo,hi=i[:n],i[-n:]; A=np.nanmean(F[lo],0); B=np.nanmean(F[hi],0); a.plot(W,A,'b',lw=.8,label=f'pred {m[lo].mean():.1f}'); a.plot(W,B,'r',lw=.8,label=f'pred {m[hi].mean():.1f}'); a.legend(); a.set_title(r.Name+f' vbroad'); a.set_xlim(846,870)
    M=np.nanmean(F,0); 
    for w0,w1 in ((847,852),(852,857),(857,861),(861,864),(864,869),(847,869)):
        g=(W>w0)&(W<w1)&np.isfinite(A)&np.isfinite(B); x=np.log(W[g]); d=np.gradient(M[g],x); hp=np.c_[np.ones(g.sum()),x-x.mean(),(x-x.mean())**2]; X=np.c_[-d/C,hp]; c,rs,_,_=np.linalg.lstsq(X,(B-A)[g],rcond=None); rr=(B-A)[g]-X@c; V=np.linalg.inv(X.T@X)*rr.var(); print(r.Name,w0,w1,'shift hi-lo %.1f+-%.1f km/s, predicted %.1f; resid %.4f depth %.3f'%(c[0],V[0,0]**.5,m[hi].mean()-m[lo].mean(),rr.std(),np.ptp(M[g])))
plt.tight_layout(); plt.savefig('v2/stack.png',dpi=65)
