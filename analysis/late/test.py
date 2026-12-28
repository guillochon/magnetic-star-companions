"""Gain in Lambda from the late sectors. usage: AP_ROOT=<root> test.py power [sets with signal, without] | cal <first> <last> | test"""
import sys, os; sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', d) for d in ('replication', 'population')]
import cal; from cal import *
T0 = 4060.  # sectors 100 and later (BTJD)
full = popfit.sectors
def gain(a):
    b, fx, y, n = a; t, y0, e = full(b.tic); y = y0 if y is None else y; m = t < T0; r = []
    for q in (np.ones(len(t), bool), m): popfit.sectors = lambda _, q=q: (t[q], y[q], e[q]); r.append(popfit.randstar((b, fx, None, n)))
    popfit.sectors = full; return r[0]-r[1]
if __name__ == '__main__':
    N = [b for b in ORB if (lambda t: (t > T0).any() and (t < T0).sum() >= 3)(full(b.tic)[0])]; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g']); H_ = os.path.dirname(os.path.abspath(__file__))+'/'
    def sets(Q, on, seeds, n): R = np.array(Q.map(gain, [(b, fx, simy(b, fx, on, s), n) for s in seeds for b in N], chunksize=6)).reshape(len(seeds), len(N), n+1).sum(1); return (1+(R[:, 1:] >= R[:, :1]).sum(1))/(n+1)
    with Pool(6) as Q:
        if sys.argv[1] == 'power':
            for on, k in ((True, int(sys.argv[2])), (False, int(sys.argv[3]))): p = sets(Q, on, range(9000, 9000+k), 99); print(len(N), 'stars', sum(int((full(b.tic)[0] > T0).sum()) for b in N), 'late sectors', 'signal' if on else 'no signal', 'passes', (p < .05).mean().round(2), 'median p', np.median(p).round(3), flush=True)
        if sys.argv[1] == 'cal':
            a, b_ = map(int, sys.argv[2:4]); p = np.concatenate([sets(Q, False, range(c, min(c+10, b_)), 199) for c in range(a, b_, 10)]); np.save(H_+f'null_{a}.npy', p); print(len(p), 'fraction below .005 .01 .02 .05 .1:', [round(float((p <= x).mean()), 3) for x in (.005, .01, .02, .05, .1)])
        if sys.argv[1] == 'test':
            R = np.array(Q.map(gain, [(b, fx, None, 5000) for b in N], chunksize=1)); s = R.sum(0); print(f'{len(N)} stars gain {s[0]:.2f}, random median {np.median(s[1:]):.2f}, 95% {np.percentile(s[1:], 95):.2f}, raw p={(1+(s[1:] >= s[0]).sum())/5001:.4f}'); o = np.argsort(np.median(R[:, 1:], 1)-R[:, 0]); print('largest', [(N[i].Name, round(float(R[i, 0]), 1)) for i in o[:6]], 'smallest', [(N[i].Name, round(float(R[i, 0]), 1)) for i in o[-6:]])
            for k in (1, 3, 5): q = np.delete(R, o[:k], 0).sum(0); print('without the', k, 'largest: raw p =', round((1+(q[1:] >= q[0]).sum())/5001, 4))
