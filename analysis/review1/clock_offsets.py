"""Offsets common to all stars in each sector, from the control stars: a linear ephemeris for each star plus one offset for each sector 87-99.
The timing of the controls rests on their rotation, not on the time stamps of other stars. Then the effect on |k| of the weighed stars. usage: AP_ROOT=<root> clock_offsets.py"""
import sys, os; H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H0, '..', 'population'))
from popfit import *
def secs(tic):
    t, y, e = sectors(tic); d = pd.read_csv(A+f'timing/{tic}.csv'); g = d.groupby('sec').t.mean(); return t, y, e, np.array([g.index[np.argmin(abs(g.values-x))] for x in t])
def joint(tics, lo, hi, white=.0):
    """robust weighted fit: star terms are projected out, sector offsets shared"""
    X = {s: j for j, s in enumerate(range(lo, hi+1))}; M = np.zeros((len(X),)*2); v = np.zeros(len(X)); cnt = np.zeros(len(X), int); chi = []
    for tic in tics:
        t, y, e, s = secs(tic)
        if len(t) < 4 or not any(q in X for q in s): continue
        A1 = np.c_[np.ones(len(t)), (t-t.mean())/1000]; w0 = 1/e; r = y*w0-(A1*w0[:, None])@np.linalg.lstsq(A1*w0[:, None], y*w0, rcond=None)[0]; f = max(1., np.sqrt((r**2).sum()/(len(t)-2)))
        if f*np.median(e) > 1000: continue
        w = w0/f; Q, _ = np.linalg.qr(A1*w[:, None]); D = np.zeros((len(t), len(X)))
        for i, q in enumerate(s):
            if q in X: D[i, X[q]] = w[i]; cnt[X[q]] += 1
        D = D-Q@(Q.T@D); z = y*w-Q@(Q.T@(y*w)); M += D.T@D; v += D.T@z
    ok = np.where(np.diag(M) > 0)[0]; C = np.linalg.pinv(M[np.ix_(ok, ok)]); return np.array(list(X))[ok], C@v[ok], np.sqrt(np.diag(C)), cnt[ok], C
if __name__ == '__main__':
    for lo, hi in ((87, 99), (56, 69)):
        s, o, e, n, C = joint(CT, lo, hi); w = 1/e**2; ch = float(o@np.linalg.pinv(C)@o); print(f'sectors {lo}-{hi}: chi2 of zero offset {ch:.1f} for {len(s)} sectors; mean {np.sum(w*o)/w.sum():.1f} +- {w.sum()**-.5:.1f} s')
        for a in zip(s, o.round(0), e.round(0), n): print('  sector %d offset %6.0f +- %4.0f s  (%d stars)' % a)
    late = pd.read_csv(os.path.join(H0, '..', 'companions', 'companions.csv')); rng = np.random.default_rng(1); BL2 = {b.Name: b for b in ORB}; print('|k| of the weighed stars: all sectors; without 87-99; scatter of |k| for random common offsets of 20 s per sector')
    for nm in late.Name:
        if nm not in BL2 or late.set_index('Name').chi[nm] > 3: continue
        b = BL2[nm]; t, y, e, s = secs(b.tic); D = draws(b, 1, rng); h = kep(t, *D.T[:4])[0]*D[0, 4]
        def kfit(m, y): X = np.c_[np.ones(m.sum()), (t[m]-t.mean())/1000, h[m]]/e[m][:, None]; c = np.linalg.lstsq(X, y[m]/e[m], rcond=None)[0]; return c[2], np.sqrt(np.linalg.pinv(X.T@X)[2, 2])
        al = np.ones(len(t), bool); in_ = (s >= 87) & (s <= 99); k, dk = kfit(al, y); mm = ~in_; k2 = kfit(mm, y) if mm.sum() >= 4 else (np.nan, np.nan)
        shift = lambda: np.where(in_, rng.normal(0, 20, 13)[np.clip(s-87, 0, 12)], 0); off = np.std([abs(kfit(al, y+shift())[0]) for _ in range(200)])
        print(f'  {nm:24s} {abs(k):.2f}+-{dk:.2f}  {abs(k2[0]):.2f}+-{k2[1]:.2f}  n {len(t)} of which 87-99: {in_.sum()}  scatter {off:.3f}')
