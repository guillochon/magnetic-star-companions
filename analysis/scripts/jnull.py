"""Chance test for HD 64369: same wave with random phase, |k|=1 required; and chi2 profile over period."""
import sys;sys.path.insert(0,'v2')
import json,jfit
from jfit import *
D0=setup('HD 64369',.312)
def draw(s):
    D=dict(D0); rng=np.random.default_rng(1000+s)
    if s>=0:
        w=1/D0['et']; T=D0['tt']; P=3100.; H=np.c_[np.ones_like(T),T/1000-2.5,np.sin(2*np.pi*T/P),np.cos(2*np.pi*T/P),np.sin(4*np.pi*T/P),np.cos(4*np.pi*T/P)]; c=np.linalg.lstsq(H*w[:,None],D0['oc']*w,rcond=None)[0]; r=D0['oc']-H@c; ph=rng.uniform(0,2*np.pi)
        H2=np.c_[H[:,:2],np.sin(2*np.pi*T/P+ph),np.cos(2*np.pi*T/P+ph),np.sin(4*np.pi*T/P+2*ph),np.cos(4*np.pi*T/P+2*ph)]; D['oc']=H2@c+r[rng.permutation(len(r))]*1.
    b=min([run(D,.02,k,5,s+7).cost*2 for k in(1.,-1.)]); return s,b
def prof(a):
    P,k=a; b=None; rng=np.random.default_rng(3); D=D0; lo=np.log(P)
    for ec in(-2,-1,0,.6):
        for tp in(.1,.35,.6,.85):
            X,Y=ell(D['t'],P,.95/(1+np.exp(-ec)),tp*P); w=1/np.hypot(D['e'],.02); M=np.c_[D['L'],X*D['c'],X*D['s'],Y*D['c'],Y*D['s']]; co,_=solve(M,D['y'],w)
            try: q=least_squares(lambda p:model(D,np.r_[lo,p],.02,k),np.r_[ec,tp,co[6:10]],x_scale=np.r_[.5,.05,np.full(4,max(.1,abs(co[6:10]).max()*.2))],max_nfev=50)
            except Exception: continue
            if b is None or q.cost<b[0]: b=(q.cost,q.x)
    A,T,d,m=model(D,np.r_[lo,b[1]],.02,k,True); return P,k,2*b[0],A,T,d['e'],d['inc'],d['a1_AU'],list(b[1])
if __name__=='__main__':
    with Pool(6) as q:
        pr=q.map(prof,[(P,-1.) for P in(2400,2800,3200,3700,4300,5000,6000,7300,9000,12000,18000)],chunksize=1); json.dump(pr,open('v2/prof.json','w'),default=float)
        for z in pr:
            f=z[7]**3/(z[0]/365.25)**2; m2=1.
            for _ in range(80): m2=(f*(2.5+m2)**2)**(1/3)
            print('P %6d chi2 %.1f (ast %.1f time %.1f) e %.2f i %.1f a1 %.2f AU  M2(2.5) %.2f'%(z[0],*z[2:8],m2),flush=True)
        R=q.map(draw,[-1]+list(range(60)),chunksize=1); real=R[0][1]; n=np.array([r[1] for r in R[1:]]); print('real',round(real,1),'null quantiles 0/5/25/50',np.percentile(n,[0,5,25,50]).round(1),'as good',(n<=real).sum(),'of',len(n)); json.dump([real,list(n)],open('v2/jnull.json','w'))
