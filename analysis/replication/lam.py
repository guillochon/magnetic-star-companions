"""Secondary test: Lambda of ../population for the timed new stars: all, or only those not eligible for the first test. usage: AP_ROOT=<root> lam.py power | test  all | rest  [sets with signal, sets without]"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'population'))
from popfit import *
def pv(R): s = R.sum(0); return (1+(s[1:] >= s[0]).sum())/s.size, s
if __name__ == '__main__':
    N = [b for b in ORB if sys.argv[2] == 'all' or str(b.elig) != 'True']; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    with Pool(6) as Q:
        if sys.argv[1] == 'power':
            for on, m in ((True, int(sys.argv[3])), (False, int(sys.argv[4]))):
                if m == 0: continue
                R = np.array(Q.map(randstar, [(b, fx, simy(b, fx, on, 7000+s), 99) for s in range(m) for b in N], chunksize=8)).reshape(m, len(N), 100); p = np.array([pv(r)[0] for r in R]); print(len(N), 'stars', 'signal' if on else 'no signal', 'passes', (p < .05).mean().round(2), 'median p', np.median(p).round(3))
        else:
            R = np.array(Q.map(randstar, [(b, fx, None, 5000) for b in N], chunksize=1)); p, s = pv(R); print(f'SECONDARY {len(N)} stars Lambda {s[0]:.2f}, random median {np.median(s[1:]):.2f}, 95% {np.percentile(s[1:], 95):.2f}, p={p:.4f}'); o = np.argsort(np.median(R[:, 1:], 1)-R[:, 0])
            print('largest', [(N[i].Name, round(R[i, 0], 1)) for i in o[:5]], '| without them p =', pv(np.delete(R, o[:5], 0))[0]); print('smallest', [(N[i].Name, round(R[i, 0], 1)) for i in o[-3:]])
