"""ln L ratio of one star for many time series at once; the same numbers as randstar in ../population/popfit.py"""
import sys, os; H0 = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(H0, '..', d) for d in ('replication', 'population')]
import ctypes, functools
if os.name == 'nt': ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x4000)
from cal import *
import popfit
popfit.sectors = sectors = functools.lru_cache(None)(popfit.sectors)
def lam(b, fx, t, e, Y, nrep):
    """Y[epoch, series]; returns [series, 1+nrep]: the DR4 orbit, then nrep random orbits"""
    r = np.random.default_rng(seed(b.tic)+7); D = draws(b, ND, r); n = len(t); X = np.c_[np.ones(n), (t-t.mean())/1000]; tt = (t-t.min())/YR; W = np.minimum.outer(tt, tt); H_ = []
    for i in range(nrep+1):
        d = D
        if i: d = D.copy(); d[:, 2] = D[:, 2]+r.random()*b.Porb; d[:, 3] = D[:, 3]+r.random()*2*np.pi
        H_.append(kep(t, *d.T[:4])*d[:, 4:5])
    H_ = np.concatenate(H_); K = Y.shape[1]; lw = np.log(wr(*fx[:3])+1e-300); g = fx[3]; tau2 = .01; L0 = []; m = []
    for R in RG:
        C = np.diag((g*e)**2)+R*R*W; Ci = np.linalg.inv(C); F = X.T@Ci@X; P = Ci-Ci@X@np.linalg.solve(F, X.T@Ci)
        L0.append(-.5*(np.linalg.slogdet(C)[1]+np.linalg.slogdet(F)[1]+((P@Y)*Y).sum(0))); Ph = H_@P; m.append((Ph, (Ph*H_).sum(1)))
    L0 = np.array(L0)+lw[:, None]; top = L0.max(0); den = np.log(np.exp(L0-top).sum(0)); out = np.empty((K, nrep+1)); sg = [1] if b.signed else [1, -1]
    for a in range(0, K, 100):
        s = slice(a, a+100); Q = 0; V = []
        for (Ph, c), l0 in zip(m, L0):
            B = Ph@Y[:, s]; c = c[:, None]; V += [(l0[s]-top[s]-.5*np.log(1+tau2*c)+q*B-.5*c+.5*tau2*(q*B-c)**2/(1+tau2*c)).astype('f4') for q in sg]
        mx = functools.reduce(np.maximum, V).reshape(nrep+1, ND, -1).max(1)
        for v in V: Q = Q+np.exp(v.reshape(nrep+1, ND, -1)-mx[:, None]).sum(1)
        out[s] = (np.log(Q)+mx-np.log(ND*len(sg))-den[s]).T
    return out
