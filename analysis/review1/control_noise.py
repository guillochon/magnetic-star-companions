"""The group tests with the real timing of control stars in place of simulated noise. Every star with an orbit is paired with every control
star, whose epochs, errors and residuals it takes; its DR4 orbit is unchanged. control_sets.py combines the pairs.
usage: AP_ROOT=<root with all stars> control_noise.py <list of TIC of the group> <processes> <out.npz>"""
from fast import *
def pair(a):
    b, c, fx, on = a; t, y, e = sectors(c)
    if on: r = np.random.default_rng([seed(b.tic), seed(c)]); D = draws(b, 2, r); y = y+r.normal(1, .1)*(1 if b.signed or r.random() < .5 else -1)*kep(t, *D[1:].T[:4])[0]*D[1, 4]
    return lam(b, fx, t, e, y[:, None], 199)[0].astype('f4')
if __name__ == '__main__':
    T = set(open(sys.argv[1]).read().split()); N = [b for b in ORB if b.tic in T]; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    n, e = [np.array([f(sectors(x)) for x in [b.tic for b in N]]) for f in (lambda s: len(s[0]), lambda s: np.median(s[2]))]; nc, ec = [np.array([f(sectors(x)) for x in CT]) for f in (lambda s: len(s[0]), lambda s: np.median(s[2]))]
    print(len(N), 'stars', len(CT), 'controls; median sectors', np.median(n), np.median(nc), 'error', np.median(e).round(), np.median(ec).round(), flush=True); G = len(N), len(CT)
    with Pool(int(sys.argv[2])) as Q: R = {on: np.array(Q.map(pair, [(b, c, fx, on) for b in N for c in CT], chunksize=32)).reshape(*G, 200) for on in (False, True)}
    np.savez_compressed(sys.argv[3], R0=R[False], R1=R[True], n=n, nc=nc, e=e, ec=ec, names=[b.Name for b in N], ctrl=CT, P=[b.Porb for b in N])
