"""One Keplerian orbit for timing + DR4 acceleration/jerk (Gaia window simulated: cubic fit over 2014.56-2020.05, reference 2017.5)."""
import sys;sys.path.insert(0,'v2')
from blind import *
from scipy.optimize import least_squares
G=np.linspace(2014.56,2020.05,60)-2017.5; GB=936.875+G*365.25; PI=np.linalg.pinv(np.c_[np.ones(60),G,G**2/2,G**3/6])
def xyz(t,P,e,M0,a,om,ci,Om):
    M=2*np.pi*(t-2500)/P+M0; E=M+e*np.sin(M)
    for _ in range(25): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); u=X*np.cos(om)-Y*np.sin(om); v=X*np.sin(om)+Y*np.cos(om); si=np.sqrt(max(0,1-ci*ci))
    return a*(u*np.sin(Om)+v*np.cos(Om)*ci), a*(u*np.cos(Om)-v*np.sin(Om)*ci), a*v*si      # east, north, line of sight (AU)
def data(nm):
    tic=S.index[S.Name==nm][0]; t,y,e,P,sec=sectors(tic); q=AC[AC.source_id==S.loc[tic].gaia2].iloc[0]
    g=np.array([q.acceleration_ra,q.acceleration_dec,q.derivative_acceleration_ra,q.derivative_acceleration_dec])/q.parallax
    ge=np.hypot(np.array([q.acceleration_ra_error,q.acceleration_dec_error,q.derivative_acceleration_ra_error,q.derivative_acceleration_dec_error])/q.parallax,np.repeat([.05*np.hypot(*g[:2]),.05*np.hypot(*g[2:])],2))
    return t,y,e,g,ge
def res(p,t,y,e,g,ge,use):
    P=np.exp(p[0]); ec=.95/(1+np.exp(-p[1])); a=np.exp(p[3]); a_=(P,ec,p[2],a,p[4],np.tanh(p[5]),p[6]); r=[]
    if 't' in use:
        d=(y-AU*xyz(t,*a_)[2])/e; A=np.c_[np.ones_like(t),t/1000-2.5]/e[:,None]; Q,_=np.linalg.qr(A); r.append(d-Q@(Q.T@d))
    if 'g' in use:
        x,n,_=xyz(GB,*a_); cx=PI@x; cn=PI@n; r.append((np.array([cx[2],cn[2],cx[3],cn[3]])-g)/ge)
    r.append([(p[1]+1)/3*.3]); return np.concatenate(r)
def fit(D,use='tg',ns=24,seed=0):
    rng=np.random.default_rng(seed); out=[]
    for i in range(ns):
        p0=[np.log(rng.uniform(1200,6000)),rng.uniform(-3,0),rng.uniform(0,6.3),np.log(rng.uniform(.3,4)),rng.uniform(0,6.3),rng.normal(),rng.uniform(0,6.3)]
        try: s=least_squares(res,p0,args=(*D,use),bounds=([np.log(400),-6,-20,-5,-20,-4,-20],[np.log(30000),4,20,5,20,4,20]),max_nfev=120); out.append((2*s.cost,s.x))
        except Exception: pass
    return min(out,key=lambda v:v[0])
def show(D,c,x):
    P=np.exp(x[0]); a=np.exp(x[3]); r=res(x,*D,'tg'); n=len(D[0]); f=a**3/(P/365.25)**2
    m2=2.
    for _ in range(80): m2=(f*(2.5+m2)**2)**(1/3)
    return dict(chi2=round(c,1),chi2_t=round((r[:n]**2).sum(),1),chi2_g=round((r[n:n+4]**2).sum(),1),P=round(P),e=round(.95/(1+np.exp(-x[1])),2),a1=round(a,2),inc=round(np.degrees(np.arccos(np.tanh(x[5])))),M2_dark_if_M1_2p5=round(m2,2))
def nul(a):
    nm,seed=a; D=list(data(nm)); rng=np.random.default_rng(seed); x=np.array(FT[nm]); t,y,e=D[:3]; x[2]=rng.uniform(0,2*np.pi); m=AU*xyz(t,np.exp(x[0]),.95/(1+np.exp(-x[1])),x[2],np.exp(x[3]),x[4],np.tanh(x[5]),x[6])[2]; D[1]=m+np.random.default_rng(seed).normal(0,ES[nm]*e); return nm,fit(D,ns=8,seed=seed)[0]
FT={};ES={}
def main(a): nm,s,use=a; return nm,use,fit(data(nm),use,12,s)
if __name__=='__main__':
    nms=['HD 64369','HD 68476']
    with Pool(6) as q: Z=q.map(main,[(n,s,u) for n in nms for u in('t','tg') for s in range(3)],chunksize=1)
    import json; J={}
    for n in nms:
        for u in('t','tg'):
            c,x=min([z[2] for z in Z if z[0]==n and z[1]==u],key=lambda v:v[0]); print(n,u,show(data(n),c,x)); J[n+u]=[c,list(x)]
    json.dump(J,open('v2/joint.json','w'))
