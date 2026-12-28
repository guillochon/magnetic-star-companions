"""Calibration: give each eligible star another DR4 orbit; p-values should be flat. Also amplitude-fixed (|k|=1) test, post hoc."""
import sys;sys.path.insert(0,'v2')
from blind import *
import blind
Rb=pd.read_csv('v2/blind.csv',dtype={'tic':str}); E=Rb[Rb.elig]
def one(a):
    tic,j=a; r=sectors(tic); t,y,e,P,sec=r; o=orbs[j]; w=1/e; A=np.c_[np.ones_like(t),(t-2500)/1000]; yy=proj(A,w,y[None])[0]
    rng=np.random.default_rng(int(tic)%2**31+j); N=4000; tp=np.r_[o['tp'],rng.random(N)*o['Porb']]; om=np.r_[o['om'],rng.random(N)*2*np.pi]
    H=proj(A,w,o['pred']*kep(t,o['Porb'],o['ecc'],tp,om)); hh=(H**2).sum(1); k=(H@yy)/hh; G=k*k*hh; G1=np.maximum(2*(H@yy),-2*(H@yy))-hh
    return tic,j,(G[1:]>=G[0]).mean()+1/N,(G1[1:]>=G1[0]).mean()+1/N,1/np.sqrt(hh[0])
orbs=[orbit(S.loc[t].gaia2,P) for t,P in zip(E.tic,E.Prot)]
if __name__=='__main__':
    n=len(E); T=list(E.tic)
    with Pool(5) as q: Z=pd.DataFrame(q.map(one,[(t,j) for t in T for j in range(n)],chunksize=6),columns='tic j p p1 ek'.split())
    Z.to_csv('v2/swap.csv',index=False); own=Z[[T.index(a)==b for a,b in zip(Z.tic,Z.j)]]; oth=Z.drop(own.index)
    print('own',np.round(own.p.values,4),'\nown |k|=1',dict(zip(E.Name,np.round(own.p1.values,4))))
    for c in('p','p1'):
        print(c,'swapped quantiles 5/25/50/75/95',np.round(oth[c].quantile([.05,.25,.5,.75,.95]).values,3),'Fisher own',fisher(own[c]),'holdout',fisher(own[c][~E.seen.values]),'no HD63728',fisher(own[c][(E.Name!='HD 63728').values]))
    rng=np.random.default_rng(1); M={c:Z.pivot(index='tic',columns='j',values=c).loc[T].values for c in('p','p1')}
    for c in M:
        f0=-2*np.log(np.diag(M[c])).sum(); s=[]
        while len(s)<20000:
            pm=rng.permutation(n); s.append(-2*np.log(M[c][np.arange(n),pm]).sum()) 
        print(c,'orbit-permutation p of Fisher statistic',(np.sum(np.array(s)>=f0)+1)/20001)
