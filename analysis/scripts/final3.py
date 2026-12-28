import sys;sys.path.insert(0,'v2')
from blind import *
from scipy.optimize import minimize
R=pd.read_csv('v2/blind.csv',dtype={'tic':str}); E=R[R.elig].copy(); K=pd.read_csv('v2/krv.csv').query('not ctl').set_index('Name'); C=pd.read_csv('v2/krv.csv').query('ctl'); rng=np.random.default_rng(5); out=[]
for _,r in E.iterrows():
    t,y,e,P,sec=sectors(r.tic); sid=S.loc[r.tic].gaia2; q=O[(O.source_id==sid)&(O.solution_type==r.type)].iloc[0]; N=4000; d=lambda a,b:rng.normal(a,b if np.isfinite(b) else 0,N)
    Pb=d(q.period,q.period_error); ec=np.clip(d(q.eccentricity,q.eccentricity_error),0,.95); tp=d(q.t_periastron,q.t_periastron_error)+936.875; om=np.radians(d(q.arg_periastron,q.arg_periastron_error)); a=d(q.semi_major_axis,q.semi_major_axis_error)/d(q.parallax,q.parallax_error)*AU*np.sin(np.radians(d(q.inclination,q.inclination_error)))
    if q.eccentricity<.1: om=np.radians(q.arg_periastron)+2*np.pi*(tp-q.t_periastron-936.875)/q.period   # near-circular: keep the mean longitude
    w=1/e; A=np.c_[np.ones_like(t),t/1000-2.5]; yy=proj(A,w,y[None])[0]; ks=[];lw=[]
    for j in range(N if N<1500 else 1500):
        h=proj(A,w,a[j]*kep(t,Pb[j],ec[j],tp[j],om[j]))[0]; k=(h@yy)/(h@h); ks.append(k+rng.normal()/np.sqrt(h@h)); lw.append(.5*k*k*(h@h)-.5*np.log(h@h))
    ks=np.array(ks); W=np.exp(np.array(lw)-max(lw)); W/=W.sum(); o=np.argsort(ks); cs=np.cumsum(W[o]); m,l,u=[ks[o][np.searchsorted(cs,x)] for x in(.5,.16,.84)]; pos=W[ks>0].sum(); rk=K.loc[r.Name]
    out.append(dict(Name=r.Name,tic=r.tic,source_id=sid,seen=r.seen,G=rk.G,Prot=P,Porb=r.Porb,ecc=r.ecc,a0=r.a0,plx=r.plx,inc=r.inc,pred=r.pred,n=r.n,med_err=r.med_err,k=r.k,ek=r.ek,p=r.p,chi1=r.chi1,k_mc=m,k_lo=l,k_hi=u,psign=max(pos,1-pos),kRV=rk.k_RV,eRV=rk.e,Kpred=rk.Kpred,neff=1/(W**2).sum()))
D=pd.DataFrame(out).sort_values('p'); D.to_csv('v2/final_table.csv',index=False); pd.set_option('display.width',230); print(D.drop(columns=['tic','source_id','a0','plx']).round(3).to_string())
al=np.sign(D.k)*D.kRV; w=1/(D.eRV**2+.2**2); m=(al*w).sum()/w.sum(); print('aligned RV ratio %.2f+-%.2f'%(m,1/np.sqrt(w.sum())))
n=len(D); sg=((np.arange(2**n)[:,None]>>np.arange(n))&1)*2-1; v=(sg*(D.kRV*w).values).sum(1); print('sign-flip p (all 18)',(v>=(al*w).sum()-1e-9).mean()); g=(abs(D.kRV)/D.eRV>2).values; print('RV>2sigma',g.sum(),'agree',(al[g]>0).sum()); g=(abs(D.kRV)/D.eRV>3).values; print('RV>3sigma',g.sum(),'agree',(al[g]>0).sum())
print('positive control k_RV mean',(C.k_RV/(C.e**2+.1**2)).sum()/(1/(C.e**2+.1**2)).sum(),'range',C.k_RV.min(),C.k_RV.max())
def nl(p,k,s): v=s**2+np.exp(p[1])**2; f=lambda q:np.exp(-(k-q)**2/2/v)/np.sqrt(v); return -np.log(.5*f(p[0])+.5*f(-p[0])).sum()
for nm,x in(('all',D),('no HD 63204',D[D.Name!='HD 63204']),('no 63204,210071',D[~D.Name.isin(['HD 63204','HD 210071'])])):
    b=minimize(nl,[1,-1.5],args=(x.k.values,x.ek.values),method='Nelder-Mead'); bs=[minimize(nl,b.x,args=(x.k.values[i],x.ek.values[i]),method='Nelder-Mead').x for i in rng.integers(0,len(x),(200,len(x)))]; bs=np.array(bs); print(nm,'mean |k| %.3f +- %.3f, scatter %.3f (%.3f-%.3f)'%(b.x[0],bs[:,0].std(),np.exp(b.x[1]),*np.exp(np.percentile(bs[:,1],[16,84]))))
# intrinsic period change
c=pd.read_csv('v2/ctrl.csv',dtype={'tic':str}); rows=[]
for _,r in c.iterrows():
    t,y,e,P,sec=sectors(r.tic)
    if len(t)<5 or np.ptp(t)<1400: continue
    x=(t-2500)/365.25; A=np.c_[np.ones_like(x),x,x**2]/e[:,None]; V=np.linalg.inv(A.T@A); q=V@A.T@(y/e); ch=((y/e-A@q)**2).sum()/max(1,len(t)-3); f=max(1,ch)**.5; rows.append(dict(tic=r.tic,Name=r.Name,nss=r.nss,ruwe=r.ruwe,n=len(t),span=np.ptp(t)/365.25,Prot=P,med_err=np.median(e),curv=2*q[2],e_curv=2*V[2,2]**.5*f))
Q=pd.DataFrame(rows); yr=365.25*86400; Q['PdotP_Myr']=Q.curv/yr*1e6; Q['e_PdotP_Myr']=Q.e_curv/yr*1e6; Q.to_csv('v2/curv.csv',index=False); G=Q[(~Q.nss)&(Q.ruwe<1.2)]; print('controls with curvature',len(G),'median error s/yr2',G.e_curv.median().round(1),'>4 sigma',(abs(G.curv)>4*G.e_curv).sum()); print(G[abs(G.curv)>4*G.e_curv].round(3).to_string()); gg=G[G.e_curv<10]; print('best (<10 s/yr2)',len(gg),'median |curv|',abs(gg.curv).median().round(2),'95% limit median on |Pdot/P| /Myr',((abs(gg.curv)+2*gg.e_curv)/yr*1e6).median().round(2))
z=Q[Q.nss&(abs(Q.curv)>4*Q.e_curv)]; print('NSS >4sigma',len(z),'of',Q.nss.sum())
