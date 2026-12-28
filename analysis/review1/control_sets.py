"""False-positive rate of a group test with real control noise. A set gives each star of the group a different control star, drawn among
those with a similar number of sectors and error. The same is done with random orbits in place of the DR4 orbits: one random orbit per star is
fixed, and the rate is measured over the sets. usage: control_sets.py <out.npz of control_noise.py> <observed Lambda minus its random median>"""
import sys, numpy as np
Z = np.load(sys.argv[1]); R0, R1 = Z['R0'], Z['R1']; n, nc, e, ec = Z['n'], Z['nc'], Z['e'], Z['ec']; S, C, K = R0.shape; ob = float(sys.argv[2]); rng = np.random.default_rng(4)
W = -.5*((n[:, None]-nc)/1.5)**2-.5*((np.log(e)[:, None]-np.log(ec))/.5)**2; NS, NR = 400, 1500
def rates(R, W, fixed):
    """rows: choices of the 'true' orbit of every star (column 0 is DR4); returns p[choice, set] and excess"""
    P = np.zeros((len(fixed), NS)); X = P.copy()
    for s in range(NS):
        J = assign(W); M = R[np.arange(S), J]; T = sum(M[i, 1+rng.integers(K-1, size=NR)] for i in range(S))
        T0 = M[np.arange(S)[None], fixed].sum(1); P[:, s] = (1+(T[None] >= T0[:, None]).sum(1))/(NR+1); X[:, s] = T0-np.median(T)
    return P, X
def assign(W):
    left = np.ones(C, bool); J = np.zeros(S, int)
    for i in rng.permutation(S): w = np.where(left, np.exp(np.maximum(W[i], -50)), 0); J[i] = rng.choice(C, p=w/w.sum()); left[J[i]] = False
    return J
if __name__ == '__main__':
    F = np.vstack([np.zeros((1, S), int), 1+rng.integers(K-1, size=(400, S))]); G = np.zeros((1, S), int)
    ex = np.array([np.std(R0[:, j]) for j in range(C)]); worst = np.argsort(-ex)[:6]; print('controls with the largest spread of Lambda:', [(str(Z['ctrl'][j]), round(float(ex[j]), 2)) for j in worst], 'median', np.median(ex).round(2))
    for nm, w in (('any control', np.zeros((S, C))), ('similar controls', W)):
        P, X = rates(R0, w, F); r = (P <= .05).mean(1); q = (X >= ob).mean(1)
        print(f'{nm}: rate of p<=0.05 with the DR4 orbits {r[0]:.3f}; with random orbits mean {r[1:].mean():.3f}, 16-84% {np.percentile(r[1:], 16):.3f}-{np.percentile(r[1:], 84):.3f}, 95% {np.percentile(r[1:], 95):.3f}, fraction of choices with at least the DR4 rate {(r[1:] >= r[0]).mean():.3f}')
        print(f'   Lambda excess as large as observed ({ob}): DR4 orbits {q[0]:.4f} of sets, random orbits {q[1:].mean():.5f}, 1% of all random choices and sets exceed {np.percentile(X[1:], 99):.1f}, 0.1% {np.percentile(X[1:], 99.9):.1f}, max {X[1:].max():.1f}')
        P, X = rates(R1, w, G); print('   signal added: p<=0.05 in', (P <= .05).mean(), 'median excess', np.median(X).round(1))
