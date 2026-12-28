"""Population model of PLAN.md (with its amendments). Functions only; the commands are in run.py."""
import os
for v in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
import sys,json,time,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from scipy.special import logsumexp; from scipy.optimize import minimize; from multiprocessing import Pool
if os.name=='nt': import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
H=os.path.dirname(os.path.abspath(__file__)).replace('\\','/')+'/'; A=os.environ.get('AP_ROOT',H+'..').replace('\\','/').rstrip('/')+'/'; AU=499.004784; YR=365.25
KG=np.arange(-5,5.001,.02); RG=np.r_[0,np.logspace(.4,3.4,13)]; GG=np.array([.3,.4,.53,.7,.93,1.25,1.7,2.4,3.4]); ND=100
S=pd.read_csv(A+'inputs/stars.csv',dtype=str).set_index('TIC'); O=pd.read_csv(A+'inputs/orb.csv',dtype={'source_id':str}); BL=pd.read_csv(A+'blind.csv',dtype={'tic':str})
def sectors(tic):  # identical to scripts/blind.py
    d=pd.read_csv(A+f'timing/{tic}.csv'); d=d[(d.sc>.6)&(d.sc<1.6)&d.src.isin(['P','Q'])]
    if len(d)==0: return None
    hp=d.pivot_table(index=['sec','src'],columns='half',values='oc'); hd=(hp[0]-hp[1]).abs().dropna()/2 if {0,1}<=set(hp.columns) else pd.Series(dtype=float)
    g=d.groupby(['sec','src']).agg(t=('t','mean'),oc=('oc','mean'),e=('e','mean'),n=('e','size')).reset_index(); g['e']/=np.sqrt(g.n); p=g.pivot(index='sec',columns='src',values='oc')
    if {'P','Q'}<=set(p.columns):
        q=(p.P-p.Q).dropna(); m=1.4826*np.median(abs(q-q.median())) if len(q)>=4 else np.inf; g=g[~g.sec.isin(q.index[abs(q-q.median())>5*m])]
    m=g.groupby('sec').agg(t=('t','mean'),oc=('oc','mean'),e=('e','mean')); return m.t.values,m.oc.values,np.maximum(m.e.values,hd.median() if len(hd) else 0)
def kep(t,P,e,tp,om):
    P,e,tp,om=[np.atleast_1d(x)[:,None] for x in(P,e,tp,om)]; M=2*np.pi*(((t[None]-tp)/P)%1); E=M+e*np.sin(M)
    for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return (1-e*e)/(1+e*np.cos(nu))*np.sin(nu+om)
def cmat(s):
    v=np.array([float(x) for x in s.strip('"[](){}').split(',')]); n=int((1+np.sqrt(1+8*len(v)))/2); M=np.eye(n); iu=[(i,j) for j in range(1,n) for i in range(j)]
    for (i,j),x in zip(iu,v): M[i,j]=M[j,i]=x
    return M
def draws(b,n,rng):
    """orbits drawn from the DR4 errors; first row is the catalog orbit. columns P,e,tp,om,amp(s)"""
    q=O[(O.source_id==S.loc[b.tic].gaia2)&(O.solution_type==b.type)&((O.period/b.Porb-1).abs()<1e-6)].iloc[0]; d=np.pi/180
    if b.type=='Orbital':
        x0=np.array([q.semi_major_axis,q.arg_periastron,q.pos_ascending_node,q.inclination,q.eccentricity,q.period,q.t_periastron]); s=np.array([q.semi_major_axis_error,q.arg_periastron_error,q.pos_ascending_node_error,q.inclination_error,q.eccentricity_error,q.period_error,q.t_periastron_error]); C=cmat(q.correlations)[5:,5:]
    else:
        x0=np.array([1,q.arg_periastron,0,0,q.eccentricity,q.period,q.t_periastron]); s=np.array([0,q.arg_periastron_error,0,0,q.eccentricity_error,q.period_error,q.t_periastron_error]); C=np.eye(7); C[1,6]=C[6,1]=.99
        s[0]=(q.semi_major_axis_error/q.semi_major_axis if b.type=='AstroSpectroSB1' else q.semi_amplitude_primary_error/q.semi_amplitude_primary)
    w,V=np.linalg.eigh(C); z=rng.standard_normal((n,7)); z[0]=0; x=x0+(z*np.sqrt(np.clip(w,0,None)))@V.T*np.nan_to_num(s); e=np.clip(np.abs(x[:,4]),0,.97)
    amp=x[:,0]/q.parallax*AU*np.sin(x[:,3]*d) if b.type=='Orbital' else b.pred*np.clip(x[:,0],.05,None)
    return np.c_[np.clip(x[:,5],.2*q.period,None),e,x[:,6]+936.875,x[:,1]*d,amp]
def table(t,y,e,D,signed,white=False,seed=0):
    """L0[g,r] and Lk[g,r,k]: log likelihood without and with k h(t), linear ephemeris and orbit draws integrated out"""
    n=len(t); X=np.c_[np.ones(n),(t-t.mean())/1000]; h=kep(t,*D.T[:4])*D[:,4:5] if D is not None else None; tt=(t-t.min())/YR; W=np.eye(n) if white else np.minimum.outer(tt,tt)
    L0=np.zeros((len(GG),len(RG))); Lk=np.zeros((len(GG),len(RG),len(KG))) if D is not None else None
    for i,g in enumerate(GG):
        for j,r in enumerate(RG):
            C=np.diag((g*e)**2)+r*r*W; Ci=np.linalg.inv(C); F=X.T@Ci@X; P=Ci-Ci@X@np.linalg.solve(F,X.T@Ci); L0[i,j]=-.5*(np.linalg.slogdet(C)[1]+np.linalg.slogdet(F)[1]+y@P@y)
            if D is None: continue
            Ph=h@P; b=Ph@y; c=(Ph*h).sum(1); q=b[:,None]*KG-.5*c[:,None]*KG**2; Lk[i,j]=L0[i,j]+logsumexp(q,axis=0)-np.log(len(D))
    if D is not None and not signed: Lk=np.logaddexp(Lk,Lk[:,:,::-1])-np.log(2)
    return L0,Lk
def wr(fw,m,s):
    l=np.log10(RG[1:]); p=np.exp(-.5*((l-m)/s)**2); return np.r_[1-fw,fw*p/p.sum()]
def wg(g0,sg):
    p=np.exp(-.5*(np.log(GG/g0)/sg)**2)+1e-300; return p/p.sum()
def lostL(tic):
    """log likelihood when the rotation count is lost: scatter of a uniform phase"""
    t,y,e=sectors(tic); return lostY(t,y,e,float(S.loc[tic].Period)*86400)
def lostY(t,y,e,P):
    n=len(t); X=np.c_[np.ones(n),(t-t.mean())/1000]; v=e**2+P*P/12; F=(X/v[:,None]).T@X; b=np.linalg.solve(F,(X/v[:,None]).T@y); u=y-X@b; return -.5*(np.log(v).sum()+np.linalg.slogdet(F)[1]+(u*u/v).sum())
def prep(B0,Bk,Bl,C0,Cl):
    """scaled exponentials, so that each evaluation is only a few matrix products"""
    q=lambda *a:np.max([np.reshape(x,(len(x),-1)).max(1) for x in a],0)
    m=q(B0,Bk,Bl) if B0 is not None else None; c=q(C0,Cl) if C0 is not None else None; ex=lambda x,m:np.exp(np.maximum(x-m.reshape((-1,)+(1,)*(x.ndim-1)),-300))
    return (None,)*3 if B0 is None else (ex(B0,m),ex(Bk,m).astype('f4'),ex(Bl,m)),(None,)*2 if C0 is None else (ex(C0,c),ex(Cl,c))
def lnL(th,Z):
    phi,mu,tau,fw,m,s,g0,sg,fl=th; (b0,bk,bl),(c0,cl)=Z; W=(wg(g0,sg)[:,None]*wr(fw,m,s)[None]).ravel(); out=0.
    if b0 is not None: pk=np.exp(-.5*((KG-mu)/tau)**2); pk=(pk/pk.sum()).astype('f4'); out+=np.log((1-fl)*((1-phi)*b0.reshape(len(b0),-1)@W+phi*((bk@pk).reshape(len(b0),-1)@W))+fl*bl+1e-300).sum()
    if c0 is not None: out+=np.log((1-fl)*(c0.reshape(len(c0),-1)@W)+fl*cl+1e-300).sum()
    return float(out)
LO=np.array([0,0,.02,0,.7,.1,.2,.05,0]); HI=np.array([1,2.5,1,1,3.2,1,3,1,.5]); NM=['phi','mu','tau','f_w','m_r','s_r','g0','s_g','f_lost']
def mcmc(Z,seed=0,nw=36,ns=2000,burn=700):
    Z=prep(*Z)
    """affine-invariant ensemble sampler (Goodman & Weare 2010)"""
    r=np.random.default_rng(seed); f=lambda x:lnL(x,Z) if np.all((x>=LO)&(x<=HI)) else -np.inf
    x=LO+(HI-LO)*r.uniform(.15,.85,(nw,9)); p=np.array([f(q) for q in x]); out=[]
    for k in range(ns):
        for a in(0,1):
            I=np.arange(a,nw,2); J=np.arange(1-a,nw,2)
            for i in I:
                z=(1+r.random())**2/2; j=r.choice(J); y=x[j]+z*(x[i]-x[j]); q=f(y)
                if np.log(r.random())<8*np.log(z)+q-p[i]: x[i],p[i]=y,q
        if k>=burn: out.append(x.copy())
    return np.concatenate(out)
def summ(c): return {n:[round(float(v),3) for v in np.percentile(c[:,i],[50,2.5,16,84,97.5])] for i,n in enumerate(NM)}
from types import SimpleNamespace as _NS
ORB=[b for b in (_NS(**r) for r in BL.to_dict('records')) if (lambda r:r is not None and len(r[0])>=3)(sectors(b.tic))]
_c=pd.read_csv(A+'ctrl.csv',dtype={'tic':str}); CT=_c[(~_c.nss.astype(bool))&(_c.ruwe<1.2)&(_c.n>=4)].tic.tolist(); FIX=H+'controls.json'
def seed(t): return int(t)%2**31
def stack(l): return tuple(np.array([x[i] for x in l]) for i in range(len(l[0])))
def otab(a):
    b,mode,white=a; t,y,e=sectors(b.tic); rng=np.random.default_rng(seed(b.tic)); D=draws(b,ND,rng); return (*table(t,y,e,D,b.signed,white),lostL(b.tic))
def ctab(a): return table(*sectors(a[0]),None,True,a[1])[0],lostL(a[0])
def swaptab(a):
    b,c=a; t,y,e=sectors(b.tic); return table(t,y,e,draws(c,ND,np.random.default_rng(seed(b.tic))),c.signed)+(lostL(b.tic),)
def simstar(a):
    """one star with real epochs, errors and a random orbit draw, everything else drawn from th"""
    b,th,s=a; is_o=hasattr(b,'tic'); tic=b.tic if is_o else b; r=np.random.default_rng([seed(tic),s]); t,_,e=sectors(tic); phi,mu,tau,fw,m,sr,g0,sg,fl=th; P=float(S.loc[tic].Period)*86400; y=g0*np.exp(sg*r.standard_normal())*e*r.standard_normal(len(t))
    if r.random()<fw: tt=(t-t.min())/YR; y+=10**r.normal(m,sr)*np.cumsum(np.sqrt(np.diff(tt,prepend=0))*r.standard_normal(len(t)))
    lost=r.random()<fl
    if lost: y+=P*(r.random(len(t))-.5)
    if not is_o: return table(t,y,e,None,True)[0],lostY(t,y,e,P)
    D=draws(b,ND+1,r); k=r.normal(mu,tau) if r.random()<phi else 0; k*=1 if b.signed or r.random()<.5 else -1; y=y+k*kep(t,*D[-1:].T[:4])[0]*D[-1,4]
    return (*table(t,y,e,D[:ND],b.signed),lostY(t,y,e,P))
def randstar(a):
    """real data, nrep orbits with random periastron time and angle; returns ln L(traced)-ln L(not) for the fixed test values"""
    b,fx,y,nrep=a; t,y0,e=sectors(b.tic); y=y0 if y is None else y; w=wr(*fx[:3]); g=fx[3]; r=np.random.default_rng(seed(b.tic)+7); D=draws(b,ND,r); n=len(t); X=np.c_[np.ones(n),(t-t.mean())/1000]; tt=(t-t.min())/YR; W=np.minimum.outer(tt,tt); mu,tau=1.,.1
    q=np.zeros((nrep+1,len(RG),2)); H_=[]
    for i in range(nrep+1):
        d=D
        if i: d=D.copy(); d[:,2]=D[:,2]+r.random()*b.Porb; d[:,3]=D[:,3]+r.random()*2*np.pi
        H_.append(kep(t,*d.T[:4])*d[:,4:5])
    H_=np.array(H_); sg=[1] if b.signed else [1,-1]; L1=np.zeros((nrep+1,len(RG))); L0=np.zeros(len(RG))
    for j,R in enumerate(RG):
        C=np.diag((g*e)**2)+R*R*W; Ci=np.linalg.inv(C); F=X.T@Ci@X; P=Ci-Ci@X@np.linalg.solve(F,X.T@Ci); a_=y@P@y; L0[j]=-.5*(np.linalg.slogdet(C)[1]+np.linalg.slogdet(F)[1]+a_); Ph=H_@P; B=Ph@y; c=(Ph*H_).sum(2)
        l=[-.5*np.log(1+tau**2*c)+s*mu*B-.5*mu**2*c+.5*tau**2*(s*B-mu*c)**2/(1+tau**2*c) for s in sg]; L1[:,j]=L0[j]+logsumexp(np.concatenate(l,1),axis=1)-np.log(ND*len(sg))
    lw=np.log(w+1e-300); return logsumexp(L1+lw,axis=1)-logsumexp(L0+lw)
def simy(b,fx,on,s):
    r=np.random.default_rng([seed(b.tic),s,5]); t,_,e=sectors(b.tic); fw,m,sr,g=fx; y=g*e*r.standard_normal(len(t))
    if r.random()<fw: tt=(t-t.min())/YR; y+=10**r.normal(m,sr)*np.cumsum(np.sqrt(np.diff(tt,prepend=0))*r.standard_normal(len(t)))
    if on: D=draws(b,2,r); y+=r.normal(1,.1)*(1 if b.signed or r.random()<.5 else -1)*kep(t,*D[1:].T[:4])[0]*D[1,4]
    return y
