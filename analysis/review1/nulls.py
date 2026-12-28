"""Finer calibration of the fourth test and of the prediction test. The stars are independent in simulations without a signal,
so the Lambda of a set is the sum of one realization of each star. We keep R realizations per star, each with 199 random orbits,
and combine them into many sets. usage: AP_ROOT=<root> nulls.py new|late <realizations> <processes> <scratch file.npy>"""
from fast import *
T0 = 4060.  # sectors 100 and later (BTJD)
def gain(w, b, fx, Y, n):
    t, _, e = sectors(b.tic)
    if w == 'new': return lam(b, fx, t, e, Y, n)
    m = t < T0; return lam(b, fx, t, e, Y, n)-lam(b, fx, t[m], e[m], Y[m], n)
def one(a):
    w, b, fx, nr = a; y = sectors(b.tic)[1][:, None]; Y = np.array([simy(b, fx, False, 50000+s) for s in range(nr)]).T
    return gain(w, b, fx, y, 1000)[0], gain(w, b, fx, Y, 199).astype('f4')
def sets(R, n, m, rng, chunk=200):
    """R[star, realization, 1+199]: n sets, each compared with m random orbits; returns p"""
    ns, nr, k = R.shape; p = []
    for c in range(0, n, chunk):
        q = min(chunk, n-c); i = rng.integers(nr, size=(q, ns)); T = R[np.arange(ns), i, 0].sum(1); tot = np.zeros((q, m), 'f4')
        for j in range(ns): tot += np.take_along_axis(R[j, i[:, j], 1:], rng.integers(k-1, size=(q, m)), 1)
        p.append((1+(tot >= T[:, None]).sum(1))/(m+1))
    return np.concatenate(p)
def part(a): return sets(np.load(a[0]), a[1], a[2], np.random.default_rng(a[3]))
if __name__ == '__main__':
    w, nr, np_ = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    N = ORB if w == 'new' else [b for b in ORB if (lambda t: (t > T0).any() and (t < T0).sum() >= 3)(sectors(b.tic)[0])]
    b = N[0]; t, y, e = sectors(b.tic); print('check against popfit:', np.abs(lam(b, fx, t, e, y[:, None], 50)[0]-randstar((b, fx, None, 50))).max(), flush=True)
    with Pool(np_) as Q: Z = Q.map(one, [(w, b, fx, nr) for b in N], chunksize=1)
    r = sum(x[0] for x in Z); R = np.array([x[1] for x in Z]); print(w, len(N), 'stars, real statistic', r[0].round(2), 'random median', np.median(r[1:]).round(2), flush=True)
    np.save(sys.argv[4], R)
    with Pool(np_) as Q: p = np.concatenate(Q.map(part, [(sys.argv[4], 2500, 5000, s) for s in range(8)], chunksize=1))
    rng = np.random.default_rng(2); T = np.zeros(1000000)
    for x in R: T += x[rng.integers(nr, size=len(T)), 0]
    print(w, len(p), 'sets, number with p at or below', {x: int((p <= x+1e-9).sum()) for x in (.05, .01, .005, .001, .0004, 1/5001)}, 'smallest', p.min(), '| of 1e6 sets, number with Lambda as large as the real one', int((T >= r[0]).sum()))
