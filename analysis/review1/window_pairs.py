"""Pairs of control_noise.py with the observing windows compared, and the same pairs with the window of the star itself.
For each star with an orbit and each control star: the share of the star's epochs that have their own control epoch within 120 d, the
difference of the time spans, and the ln L ratios if the star keeps its own epochs and takes the residuals and errors of the control star at
the nearest control epochs. Epochs of the star without such a partner are dropped; pairs with a share below 0.7 or fewer than 3 epochs are not used.
usage: AP_ROOT=<root with all stars> window_pairs.py <out.npz of control_noise.py> <processes> <out.npz>"""
from fast import *
from scipy.optimize import linear_sum_assignment
TOL, SHARE = 120, .7
def match(a, b):
    d = abs(a[:, None]-b); i, j = linear_sum_assignment(np.minimum(d, 1e4)); o = d[i, j] <= TOL; return i[o], j[o]
def pair(a):
    b, c, fx, on = a; t = sectors(b.tic)[0]; tc, yc, ec = sectors(c); i, j = match(t, tc)
    if len(i) < max(3, SHARE*len(t)): return np.full(200, np.nan, 'f4')
    t, y, e = t[i], yc[j], ec[j]
    if on: r = np.random.default_rng([seed(b.tic), seed(c)]); D = draws(b, 2, r); y = y+r.normal(1, .1)*(1 if b.signed or r.random() < .5 else -1)*kep(t, *D[1:].T[:4])[0]*D[1, 4]
    return lam(b, fx, t, e, y[:, None], 199)[0].astype('f4')
if __name__ == '__main__':
    Z = np.load(sys.argv[1]); by = {b.Name: b for b in ORB}; N = [by[x] for x in Z['names']]; CC = [str(c) for c in Z['ctrl']]; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    T, U = [sectors(b.tic) for b in N], [sectors(c) for c in CC]; assert [len(x[0]) for x in T] == list(Z['n']) and [len(x[0]) for x in U] == list(Z['nc'])
    share = np.array([[len(match(a[0], c[0])[0])/len(a[0]) for c in U] for a in T]); span = np.array([[np.ptp(a[0])-np.ptp(c[0]) for c in U] for a in T]); ok = share >= SHARE
    print(len(N), 'stars; controls per star with share >= 0.7: percentiles 0, 10, 25, 50, 75', np.percentile(ok.sum(1), [0, 10, 25, 50, 75]), flush=True)
    with Pool(int(sys.argv[2])) as Q: R = {on: np.array(Q.map(pair, [(b, c, fx, on) for b in N for c in CC], chunksize=16)).reshape(len(N), len(CC), 200) for on in (False, True)}
    np.savez_compressed(sys.argv[3], own0=R[False], own1=R[True], share=share, span=span)
