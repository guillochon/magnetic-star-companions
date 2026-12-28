"""The second and fourth tests without HD 132988 and without all orbits longer than 2000 d. usage: AP_ROOT=<root with all stars> long_orbits.py <list of TIC> <processes>"""
from fast import *
def one(a): b, fx = a; t, y, e = sectors(b.tic); return lam(b, fx, t, e, y[:, None], 5000)[0].astype('f4')
if __name__ == '__main__':
    T = set(open(sys.argv[1]).read().split()); N = [b for b in ORB if b.tic in T]; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    with Pool(int(sys.argv[2])) as Q: R = np.array(Q.map(one, [(b, fx) for b in N], chunksize=2))
    P = np.array([b.Porb for b in N]); nm = np.array([b.Name for b in N])
    for l, k in (('all', P > 0), ('without HD 132988', nm != 'HD 132988'), ('P < 2000 d', P < 2000), ('P < 1000 d', P < 1000)):
        s = R[k].sum(0); print(f'{l}: {k.sum()} stars, Lambda {s[0]:.1f}, random median {np.median(s[1:]):.1f}, excess {s[0]-np.median(s[1:]):.1f}, p = {(1+(s[1:] >= s[0]).sum())/5001:.4f}')
