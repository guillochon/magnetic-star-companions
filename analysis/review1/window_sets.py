"""Group tests with real control timing and matched observing windows. As control_sets.py, for three ways to choose the control stars:
'as before': similar number of sectors and error; 'similar window': also similar time span and epochs; 'own window': every star keeps its own
epochs and takes the residuals of a control of similar error at those epochs (stars without such a control stay as in 'similar window'). If no unused control is left for a star, one is used twice.
usage: window_sets.py <out.npz of control_noise.py> <out.npz of window_pairs.py> <observed Lambda minus its random median>"""
import sys, numpy as np
Z, V, ob = np.load(sys.argv[1]), np.load(sys.argv[2]), float(sys.argv[3]); S, C, K = Z['R0'].shape; NS, NR = 2000, 2000; I = np.arange(S); names = [str(x) for x in Z['names']]
le = np.log(Z['e'])[:, None]-np.log(Z['ec']); dn = Z['n'][:, None]-Z['nc']; ok = np.isfinite(V['own0'][:, :, 0]); E = -.5*(le/.5)**2
W0 = E-.5*(dn/1.5)**2; W1 = W0-.5*((1-V['share'])/.15)**2-.5*(V['span']/300)**2; W2 = np.where(ok, E-.5*((1-V['share'])/.15)**2, -np.inf); no = ~ok.any(1); W2[no] = W1[no]
own0, own1 = V['own0'].copy(), V['own1'].copy(); own0[no], own1[no] = Z['R0'][no], Z['R1'][no]; print('stars without a control for their own window:', no.sum())
def assign(W, rng):
    left = np.ones(C, bool); J = np.zeros(S, int)
    for i in rng.permutation(S):
        l = np.where(left & np.isfinite(W[i]), W[i], -np.inf)
        if not np.isfinite(l).any(): l = W[i]
        w = np.exp(l-l.max()); J[i] = rng.choice(C, p=w/w.sum()); left[J[i]] = False
    return J
def test(R, J, keep, rng, random_true=False):
    X = np.zeros((len(J), 2))
    for s, j in enumerate(J):
        M = R[I, j][keep]; T = M[np.arange(len(M))[:, None], 1+rng.integers(K-1, size=(len(M), NR))].sum(0)
        T0 = M[np.arange(len(M)), 1+rng.integers(K-1, size=len(M))].sum() if random_true else M[:, 0].sum(); X[s] = (1+(T >= T0).sum())/(NR+1), T0-np.median(T)
    return X
for nm, W, a, b in (('as before', W0, Z['R0'], Z['R1']), ('similar window', W1, Z['R0'], Z['R1']), ('own window', W2, own0, own1)):
    rng = np.random.default_rng(11); J = np.array([assign(W, rng) for _ in range(NS)]); al = np.ones(S, bool); X = test(a, J, al, rng); f = lambda A: A[I, J]
    print(f'{nm}: share of epochs matched, median {np.median(f(V["share"])):.2f}, 10% {np.percentile(f(V["share"]), 10):.2f}; |span difference| median {np.median(abs(f(V["span"]))):.0f} d; error ratio (star/control) median {np.exp(np.median(f(le))):.2f}; distinct controls per set {np.mean([len(set(x)) for x in J]):.0f}')
    print(f'   DR4 orbits: rate of p<=0.05 {(X[:, 0] <= .05).mean():.3f}; excess as large as observed in {(X[:, 1] >= ob).sum()} of {NS}; excess 95% {np.percentile(X[:, 1], 95):.1f}, 99.9% {np.percentile(X[:, 1], 99.9):.1f}, max {X[:, 1].max():.1f}')
    print(f'   random orbits: rate {(test(a, J, al, rng, True)[:, 0] <= .05).mean():.3f}; signal added: rate {(test(b, J, al, rng)[:, 0] <= .05).mean():.3f}')
    m = (np.array([a[i, J[:, i], 0]-np.median(a[i, J[:, i], 1:], axis=1) for i in range(S)])).mean(1); o = np.argsort(-m)[:3]; print('   largest mean excess of single stars:', [(names[i], int(Z['P'][i]), round(float(m[i]), 1)) for i in o])
    for lab, k in (('orbits below 2000 d', Z['P'] < 2000), ('without '+names[o[0]], I != o[0])): print(f'   {lab} ({k.sum()} stars): rate {(test(a, J, k, rng)[:, 0] <= .05).mean():.3f}', flush=True)
