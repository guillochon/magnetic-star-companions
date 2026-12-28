"""The third test. usage: AP_ROOT=<root folder> python test9.py power | test"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'population'))
from popfit import *
def job(a): return randstar(a)
def pv(R): s = R.sum(0); return (1+(s[1:] >= s[0]).sum())/s.size, s
if __name__ == '__main__':
    old = {f[:-4] for f in os.listdir(H+'../timing')}; N = [b for b in ORB if b.tic not in old]; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    print(len(N), 'stars in the test:', [(b.Name, len(sectors(b.tic)[0]), round(float(np.median(sectors(b.tic)[2]))), round(b.pred)) for b in N], '(sectors, median error s, predicted delay s)')
    with Pool(5) as Q:
        if sys.argv[1] == 'power':
            for on in (True, False): p = [pv(np.array(r))[0] for r in np.array(Q.map(job, [(b, fx, simy(b, fx, on, 9000+s), 199) for s in range(60) for b in N], chunksize=6)).reshape(60, len(N), 200)]; print('signal' if on else 'no signal', 'fraction with p<0.05:', np.mean(np.array(p) < .05).round(2), 'median p', np.median(p).round(3))
        else:
            R = np.array(Q.map(job, [(b, fx, None, 10000) for b in N], chunksize=1)); p, s = pv(R); print(f'TEST Lambda {s[0]:.2f}, random median {np.median(s[1:]):.2f}, 95% {np.percentile(s[1:], 95):.2f}, p={p:.4f}', 'PASSED' if p < .05 else 'NOT PASSED')
            for i, b in enumerate(N): print(f'{b.Name:22s} Lambda {R[i, 0]:6.2f} own p {(1+(R[i, 1:] >= R[i, 0]).sum())/10001:.3f}  test without it p={pv(np.delete(R, i, 0))[0]:.4f}')
