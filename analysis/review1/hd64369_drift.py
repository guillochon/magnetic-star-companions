"""HD 64369 with a drift of the rotation period: |k| = 1, timing alone given a quadratic term or a random walk. Run from the folder that holds v2/."""
import sys, os; sys.path.insert(0, 'v2')
import jfit; from jfit import *
def model2(D, p, jit, k, quad, rw, parts=False):
    P = np.exp(p[0]); ec = .95/(1+np.exp(-p[1])); w = 1/np.hypot(D['e'], jit); X, Y = ell(D['t'], P, ec, p[2]*P); A, B, F, G = p[3:7]
    orb = (A*X+F*Y)*D['c']+(B*X+G*Y)*D['s']; Q, _ = np.linalg.qr(D['L']*w[:, None]); z = (D['y']-orb)*w; co = np.linalg.lstsq(D['L']*w[:, None], z, rcond=None)[0]; r1 = z-Q@(Q.T@z)
    a, i, om, Om = camp(A, B, F, G); X, Y = ell(D['tt'], P, ec, p[2]*P); m = k*a/max(co[4], .05)*AU*np.sin(np.radians(i))*(X*np.sin(om)+Y*np.cos(om))
    x = D['tt']/1000-2.5; H = np.c_[np.ones_like(x), x, x*x] if quad else np.c_[np.ones_like(x), x]; ty = (D['tt']-D['tt'].min())/365.25
    W = np.linalg.inv(np.linalg.cholesky(np.diag(D['et']**2)+rw**2*np.minimum.outer(ty, ty))); q, _ = np.linalg.qr(W@H); z = W@(D['oc']-m); r2 = z-q@(q.T@z)
    if parts: c = np.linalg.lstsq(W@H, W@(D['oc']-m), rcond=None)[0]; return (r1**2).sum(), (r2**2).sum(), P, ec, i, a/co[4], c
    return np.r_[r1, r2]
def fit(a):
    P, quad, rw, k = a; D = setup('HD 64369', .312); lo = np.log(P); b = None
    for ec in (-2, -1, 0, .6):
        for tp in (.1, .35, .6, .85):
            X, Y = ell(D['t'], P, .95/(1+np.exp(-ec)), tp*P); w = 1/np.hypot(D['e'], .02); M = np.c_[D['L'], X*D['c'], X*D['s'], Y*D['c'], Y*D['s']]; co, _ = solve(M, D['y'], w)
            try: q = least_squares(lambda p: model2(D, np.r_[lo, p], .02, k, quad, rw), np.r_[ec, tp, co[6:10]], x_scale=np.r_[.5, .05, np.full(4, max(.1, abs(co[6:10]).max()*.2))], max_nfev=40)
            except Exception: continue
            if b is None or q.cost < b[0]: b = (q.cost, q.x)
    ca, ct, P, e, i, a1, c = model2(D, np.r_[lo, b[1]], .02, k, quad, rw, True); f = a1**3/(P/365.25)**2; m2 = 1.
    for _ in range(80): m2 = (f*(2.5+m2)**2)**(1/3)
    return quad, rw, k, P, 2*b[0], ca, ct, e, i, a1, m2, float(c[2])*2/1e6/86400*365.25 if quad else 0.
if __name__ == '__main__':
    if os.name == 'nt': import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x4000)
    PG = (2000, 2500, 3000, 3700, 4500, 5300, 6000, 6700, 7500, 8500, 10000, 12000, 16000)
    J = [(float(P), qd, rw, -1.) for qd, rw in ((False, 0.), (True, 0.), (False, 10.), (False, 30.), (False, 100.)) for P in PG]
    with Pool(5) as Q: Z = Q.map(fit, J, chunksize=1)
    for z in Z: print('quad %d walk %3d k %2d P %6d chi2 %.1f (ast %.1f time %.1f) e %.2f i %.1f a1 %.2f M2 %.2f Pdot/P %.2e' % z)
