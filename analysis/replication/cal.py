"""Raw p-values of Lambda in simulated sets without a signal. usage: AP_ROOT=<root> cal.py new|second <first> <last>; writes null_<which>_<first>.npy here"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'population'))
from popfit import *
import popfit
def kep(t, P, e, tp, om):
    """popfit.kep with Newton steps until converged, for speed"""
    P, e, tp, om = [np.atleast_1d(x)[:, None] for x in (P, e, tp, om)]; M = 2*np.pi*(((t[None]-tp)/P) % 1); E = M+e*np.sin(M)
    for _ in range(40):
        d = (E-e*np.sin(E)-M)/(1-e*np.cos(E)); E = E-d
        if np.abs(d).max() < 1e-9: break
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); return (1-e*e)/(1+e*np.cos(nu))*np.sin(nu+om)
slow, popfit.kep = popfit.kep, kep
if __name__ == '__main__':
    N = [b for b in ORB if sys.argv[1] == 'new' or str(b.elig) != 'True']; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g']); a, b_ = map(int, sys.argv[2:4]); p = []
    with Pool(6) as Q:
        for c in range(a, b_, 10):
            R = np.array(Q.map(randstar, [(b, fx, simy(b, fx, False, 20000+s), 199) for s in range(c, min(c+10, b_)) for b in N], chunksize=12)).reshape(-1, len(N), 200).sum(1); p += list((1+(R[:, 1:] >= R[:, :1]).sum(1))/200)
    np.save(os.path.dirname(os.path.abspath(__file__))+f'/null_{sys.argv[1]}_{a}.npy', p); print(sys.argv[1], len(p), 'fraction below .005 .01 .02 .05 .1:', [round(float(np.mean(np.array(p) <= x)), 3) for x in (.005, .01, .02, .05, .1)])
