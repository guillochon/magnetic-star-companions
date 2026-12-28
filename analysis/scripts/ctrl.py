"""Clock criterion: control stars (no DR4 non-single solution, RUWE<1.2); pipeline comparison."""
import sys;sys.path.insert(0,'v2')
import numpy as np,pandas as pd,os
from scipy.stats import chi2 as X2
from blind import *
SR=pd.read_csv('v2/src.csv',dtype={'source_id':str}); SR=SR.set_index('source_id'); no=set(O.source_id)|set(AC.source_id)
rows=[];pq=[]
for f in os.listdir('v2/toc'):
    tic=f[:-4]; sid=S.loc[tic].gaia2; r=sectors(tic)
    if r is None: continue
    t,y,e,P,sec=r
    d=pd.read_csv(f'v2/toc/{f}'); d=d[(d.sc>.6)&(d.sc<1.6)]; p=d.groupby(['sec','src']).agg(oc=('oc','mean'),e=('e','mean')).unstack('src')
    for a,b in (('P','Q'),('P','A'),('A','Q')):
        if ('oc',a) in p and ('oc',b) in p:
            q=(p['oc'][a]-p['oc'][b]).dropna()
            for s in q.index: pq.append((tic,a+b,s,q[s],np.hypot(p['e'][a][s],p['e'][b][s])))
    if len(t)<4: continue
    w=1/e; x=(t-2500)/1000; A=np.c_[np.ones_like(t),x]; yy=proj(A,w,y[None])[0]; A2=np.c_[A,x**2]; y2=proj(A2,w,y[None])[0]
    ru=SR.ruwe.get(sid,np.nan) if sid in SR.index else np.nan
    rows.append((tic,S.loc[tic].Name,sid in no,ru,len(t),np.ptp(t),np.median(e),np.sqrt(np.mean((yy/w)**2)),yy@yy/(len(t)-2),X2.sf(yy@yy,len(t)-2),yy@yy-y2@y2))
R=pd.DataFrame(rows,columns='tic Name nss ruwe n span err rms chi p dcq'.split()); R.to_csv('v2/ctrl.csv',index=False)
for nm,m in (('controls',R[(~R.nss)&(R.ruwe<1.2)]),('  controls err<100 s',R[(~R.nss)&(R.ruwe<1.2)&(R.err<100)]),('  controls n>=6',R[(~R.nss)&(R.ruwe<1.2)&(R.n>=6)]),('DR4 non-single',R[R.nss]),('  non-single err<100',R[R.nss&(R.err<100)]),('no NSS, ruwe>1.4',R[(~R.nss)&(R.ruwe>1.4)])):
    print(f'{nm:24s} n={len(m):3d} med err {m.err.median():5.0f} rms {m.rms.median():5.0f} s; consistent (p>.05) {(m.p>.05).mean():.2f}  p<1e-3 {(m.p<1e-3).mean():.2f}  med chi2r {m.chi.median():.2f}')
c=R[(~R.nss)&(R.ruwe<1.2)&(R.p<1e-3)].sort_values('chi',ascending=False); print(c.head(25).round(3).to_string())
D=pd.DataFrame(pq,columns='tic pair sec d e'.split()); D['d0']=D.d-D.groupby(['tic','pair']).d.transform('median')
for pr,g in D.groupby('pair'):
    print(pr,'n',len(g),'median |diff| s',round(g.d.abs().median(),1),'after star offset',round(g.d0.abs().median(),1),'robust sd/err',round(1.4826*(g.d0/g.e).abs().median(),2)); 
g=D[(D.pair=='PQ')&(D.e<60)]; sm=g.groupby('sec').d0.agg(['median','size']); sm=sm[sm['size']>=4]; print('sector-wide PQ offsets s (n>=4):',sm['median'].abs().median().round(1),'max',sm['median'].abs().max().round(1)); print(sm.loc[[k for k in (14,15,77,80) if k in sm.index]])
