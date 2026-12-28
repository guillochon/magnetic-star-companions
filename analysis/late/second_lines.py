"""Is the orbital change of the spectrum a pure shift of the mean spectrum? D(u) = regression of the spectra on the orbital velocity curve; a second set of lines moving the other way leaves a part of D that is not the derivative of the mean. Random orbits (same P, e) give the null."""
import sys; sys.path[:0]=['v2','.']
import warnings; warnings.filterwarnings('ignore')
from rvdr4 import *
from numpy.linalg import lstsq
def run(a):
    sid,P,nm=a; o=orbit(sid,P); t,W,F,E=load2(sid); ok=np.isfinite(F).mean(1)>.85; t,F,E=t[ok],F[ok],E[ok]; L=np.log(W); u=np.arange(np.log(847.4),np.log(868.6),9e-5); x=np.linspace(-1,1,len(u))
    A=np.array([np.interp(u,L[np.isfinite(f)],f[np.isfinite(f)]) for f in F]); B=np.c_[np.ones_like(x),x,x**2,x**3]; M=np.median(A,0)
    R=[]
    for a_ in A: D=np.c_[B,M]; R.append((a_-D@lstsq(D,a_,rcond=None)[0]))
    R=np.array(R); s=1.4826*np.median(abs(R),1); w=1/s; rot=np.array([f(2*np.pi*j*t/P) for j in(1,2) for f in(np.sin,np.cos)]).T; N=np.c_[np.ones(len(t)),rot]; Q=np.linalg.qr(N*w[:,None])[0]; Rw=R*w[:,None]; Rw=Rw-Q@(Q.T@Rw)
    g=np.gradient(np.convolve(np.pad(M,4,'edge'),np.ones(9)/9,'valid'),u)/C; G=np.c_[g,B]; Gq=np.linalg.qr(G)[0]
    def stat(tp,om):
        d=.5; z=lambda T_:o['pred']/AU*kep(T_,o['Porb'],o['ecc'],tp,om); m=(z(t+d)-z(t-d))*149597870.7/86400; m=m*w; m=m-(m@Q)@Q.T; h=np.sqrt((m**2).sum(1)); D=(m/h[:,None])@Rw; sh=(D@Gq[:,0]); res=D-(D@Gq)@Gq.T; ker=np.exp(-.5*(np.arange(-12,13)*9e-5*C/80)**2); ker/=np.sqrt((ker**2).sum()); sm=np.array([np.convolve(r,ker,'same') for r in res]); return sh**2,(sm**2).mean(1)/ (ker.sum()**0)
    r=np.random.default_rng(1); a0,b0=stat(np.array([o['tp']]),np.array([o['om']])); a1,b1=stat(r.random(2000)*o['Porb'],r.random(2000)*2*np.pi)
    vb=pd.read_csv(f'v2/ep/{sid}_EPOCH_PARAMETERS_RVS_SINGLE').vbroad.median() if os.path.exists(f'v2/ep/{sid}_EPOCH_PARAMETERS_RVS_SINGLE') else np.nan
    return f'{nm:16s} n={len(t)} vbroad {vb:.0f} | shift p={(a1>=a0).mean():.4f} | extra change: {b0[0]:.2f} vs random median {np.median(b1):.2f} 95% {np.percentile(b1,95):.2f} p={(b1>=b0).mean():.4f}'
if __name__=='__main__':
    for a in(('5847573857295847040',1.2723,'TYC 9244-433-1'),('2035017940833681792',.8606,'TYC 2660-164-1')): print(run(a),flush=True)
