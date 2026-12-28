import sys;sys.path.insert(0,'v2')
from astro import *
def setup(nm,scale=1.):
    tic=S.index[S.Name==nm][0]; sid=S.loc[tic].gaia2; T=epa(sid); t,y,e,s,c,pf,cf,n=T; L=lin(t,s,c,pf,cf); r=sectors(tic); return dict(sid=sid,t=t,y=y,s=s,c=c,L=L,e=e,tt=r[0],oc=r[1],et=r[2]*scale)
def model(D,p,jit,kfix=None,parts=False,tw=1.):
    P=np.exp(p[0]); ec=.95/(1+np.exp(-p[1])); w=1/np.hypot(D['e'],jit); X,Y=ell(D['t'],P,ec,p[2]*P); A,B,F,G=p[3:7]
    orb=(A*X+F*Y)*D['c']+(B*X+G*Y)*D['s']; Q,_=np.linalg.qr(D['L']*w[:,None]); z=(D['y']-orb)*w; co=np.linalg.lstsq(D['L']*w[:,None],z,rcond=None)[0]; r1=z-Q@(Q.T@z)
    a,i,om,Om=camp(A,B,F,G); k=p[7] if kfix is None else kfix; X,Y=ell(D['tt'],P,ec,p[2]*P); m=k*a/max(co[4],.05)*AU*np.sin(np.radians(i))*(X*np.sin(om)+Y*np.cos(om))
    wt=1/D['et']; H=np.c_[np.ones_like(D['tt']),D['tt']/1000-2.5]*wt[:,None]; q,_=np.linalg.qr(H); z=(D['oc']-m)*wt; r2=(z-q@(q.T@z))*tw
    if parts: return (r1**2).sum(),(r2**2).sum(),dict(P=P,e=ec,a0=a,inc=i,k=k,plx=co[4],a1_AU=a/co[4]),m
    return np.r_[r1,r2]
def run(D,jit,kfix=None,ns=14,seed=0,tw=1.):
    rng=np.random.default_rng(seed); best=None
    for j in range(ns):
        P=np.exp(rng.uniform(np.log(1200),np.log(9000))); ec=rng.uniform(-3,.5); tp=rng.random(); X,Y=ell(D['t'],P,.95/(1+np.exp(-ec)),tp*P); w=1/np.hypot(D['e'],jit); M=np.c_[D['L'],X*D['c'],X*D['s'],Y*D['c'],Y*D['s']]; co,_=solve(M,D['y'],w)
        p0=np.r_[np.log(P),ec,tp,co[6:10],rng.choice([-1,1])]
        try: q=least_squares(lambda p:model(D,p,jit,kfix,False,tw),p0,x_scale=np.r_[.1,.5,.05,np.full(4,max(.1,abs(co[6:10]).max()*.2)),.3],max_nfev=80)
        except Exception as ex: err=repr(ex); continue
        if best is None or q.cost<best.cost: best=q
    if best is None: print('FAIL',kfix,tw,seed,err[:150],flush=True)
    return best
def job(a):
    nm,sc,jit,kf,seed,tw=a; D=setup(nm,sc); q=run(D,jit,kf,4,seed,tw)
    if q is None: return nm,kf,tw,1e9,1e9,{},[]
    A,T,d,m=model(D,q.x,jit,kf,True); return nm,kf,tw,A,T,d,list(q.x)
if __name__=='__main__':
    J=[(nm,sc,jit,kf,s,tw) for nm,sc,jit in(('HD 64369',.312,.02),('HD 68476',1.,.02)) for kf,tw in((None,0.),(None,1.),(1.,1.),(-1.,1.)) for s in range(3)]
    with Pool(6) as q: Z=q.map(job,J,chunksize=1)
    import json; sv=[]
    for nm in('HD 64369','HD 68476'):
        D=setup(nm); print('\n',nm,'n_ast',len(D['t']),'n_time',len(D['tt']))
        for kf,tw in((None,0.),(None,1.),(1.,1.),(-1.,1.)):
            b=min([z for z in Z if z[0]==nm and z[1]==kf and z[2]==tw],key=lambda z:z[3]+z[4]*z[2]); print('  k=',kf,'timing used' if tw else 'astrometry only','chi_ast %.1f chi_time %.1f'%(b[3],b[4]),{u:round(float(v),3) for u,v in b[5].items()}); sv.append(b)
    json.dump(sv,open('v2/jfit.json','w'),default=float)
