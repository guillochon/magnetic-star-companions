"""Rotation period from binned TESS light curves alone. usage: period.py <folder of npz> <out.csv> [stars.csv with published periods, to validate]
Harmonic fits (P, P/2) in each sector, summed over sectors without phase information, 0.4-8 d; then the period is doubled if a signal at 2P is present."""
import sys, os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[v] = '1'
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
import numpy as np, pandas as pd; from multiprocessing import Pool
def segs(z):
    out = {}
    for k in z.files:
        s = int(k[1:]); a = z[k]
        if s > 200 or (k[0] == 'U' and s >= 100) or a.shape[1] < 300: continue
        if k[0] == 'S' or s not in out: out[s] = (a[0], a[1])
    return out
def chi(t, y, f, nh):
    """fraction of the variance that nh harmonics and a parabola explain beyond the parabola; clipped once"""
    x = (t-t.mean())/np.ptp(t)*2; B = np.c_[np.ones_like(x), x, x*x]; w = np.ones(len(t), bool)
    for _ in range(3): c = np.linalg.lstsq(B[w], y[w], rcond=None)[0]; r = y-B@c; s = 1.4826*np.median(abs(r[w]-np.median(r[w]))); w = abs(r) < 5*s
    Q, _ = np.linalg.qr(B[w]); r = r[w]; r = r-Q@(Q.T@r); t = t[w]; p = np.empty(len(f)); a = np.empty(len(f))
    for i, g in enumerate(f):
        M = np.column_stack([h(2*np.pi*g*k*(t-t.mean())) for k in range(1, nh+1) for h in (np.cos, np.sin)]); M = M-Q@(Q.T@M); c = np.linalg.solve(M.T@M+1e-9*np.eye(2*nh), M.T@r); p[i] = c@(M.T@r)/(r@r); a[i] = np.hypot(c[0], c[1])
    return p, a, len(r)
def star(f):
    tic = os.path.basename(f)[:-4]
    try:
        G = segs(np.load(f)); K = sorted(G)
        if len(K) < 4: return dict(tic=tic, nsec=len(K))
        F = np.arange(1/8.5, 2.6, .004); L = np.zeros(len(F))
        for s in K: p, _, n = chi(*G[s], F, 1); L += -.5*n/20*np.log(1-np.clip(p, 0, .9999))   # 20 bins (10 h) taken as one independent point
        f0 = F[L.argmax()]
        def fine(f0, nh):
            for h in (.004, .0005, .00007):
                g = f0+np.linspace(-h, h, 25); l = np.zeros(25)
                for s in K: p, _, n = chi(*G[s], g, nh); l += -.5*n/20*np.log(1-np.clip(p, 0, .9999))
                f0 = g[l.argmax()]
            return f0, l.max()
        f1, l1 = fine(f0, 2); f2 = f1; dbl = False
        if f1/2 > 1/8.5:
            r = [chi(*G[s], np.array([f1/2]), 3) for s in K]; a = np.median([x[1][0] for x in r]); b = np.median([chi(*G[s], np.array([f1]), 1)[1][0] for s in K]); g = [chi(*G[s], np.array([f1/2*.93, f1/2*1.07]), 1)[1].mean() for s in K]
            if a > .1*b and a > 3*np.median(g): f2 = fine(f1/2, 3)[0]; dbl = True
        A = np.median([chi(*G[s], np.array([f1]), 1)[1][0] for s in K]); v = np.median([chi(*G[s], np.array([f1]), 2)[0][0] for s in K])
        return dict(tic=tic, nsec=len(K), P=1/f2, P1=1/f1, doubled=dbl, A=A, frac=v)
    except Exception as ex: return dict(tic=tic, err=repr(ex)[:80])
if __name__ == '__main__':
    D = sys.argv[1]; l = [D+'/'+f for f in sorted(os.listdir(D)) if f.endswith('.npz')]
    if len(sys.argv) > 4: l = l[::int(sys.argv[4])]
    with Pool(6) as q: R = pd.DataFrame(q.map(star, l, chunksize=2))
    R.to_csv(sys.argv[2], index=False); print(len(R), 'stars', R.P.notna().sum(), 'periods')
    if len(sys.argv) > 3:
        s = pd.read_csv(sys.argv[3], dtype={'TIC': str}).set_index('TIC'); R = R[R.P.notna()].copy(); R['pub'] = R.tic.map(s.Period); x = R.P/R['pub']
        for n, h in (('1', 1), ('2', 2), ('1/2', .5)): d = (x/h-1).abs(); print('ratio', n, 'within 1%', (d < .01).sum(), 'within 3e-4', (d < 3e-4).sum(), 'median', d[d < .01].median())
        print('other', (~sum((x/h-1).abs() < .01 for h in (1, 2, .5)).astype(bool)).sum(), 'of', len(R))
