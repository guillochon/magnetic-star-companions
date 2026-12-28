"""The joint fit of ../population with the new stars. usage: AP_ROOT=<root folder> python fit9.py <group 0|1>; writes fit_*.json here"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'population'))
from popfit import *
from scipy.special import ndtr
def job(a): return mcmc(*a)
if __name__ == '__main__':
    D = os.path.dirname(os.path.abspath(__file__))+'/'; el = np.array([str(b.elig) == 'True' for b in ORB]); nm = np.array([b.Name for b in ORB]); print(len(ORB), 'stars', el.sum(), 'eligible', len(CT), 'controls')
    with Pool(5) as Q:
        C = stack(Q.map(ctab, [(c, False) for c in CT])); r = np.random.default_rng(5); V = {}
        if sys.argv[1] == '0':
            z = stack(Q.map(otab, [(b, '', False) for b in ORB], chunksize=2)); m = lambda k: tuple(x[k] for x in z); V = {'all': (*z, *C), 'without_HD_63204_HD_210071': (*m(~np.isin(nm, ['HD 63204', 'HD 210071'])), *C), 'without_the_18_stars': (*m(~el), *C)}
        else:
            for q in range(3): j = r.permutation(len(ORB)); V[f'swapped_orbits_{q+1}'] = (*stack(Q.map(swaptab, [(ORB[i], ORB[j[i]]) for i in range(len(ORB)) if i != j[i]], chunksize=2)), *C)
        out = Q.map(job, [(v, s) for v in V.values() for s in (0, 1)], chunksize=1)
        for i, k in enumerate(V):
            a, b = out[2*i:2*i+2]; c = np.concatenate([a, b]); q = summ(c); near = (1-c[:, 8])*c[:, 0]*(ndtr((1.5-c[:, 1])/c[:, 2])-ndtr((.5-c[:, 1])/c[:, 2])); q['f_near'] = [round(float(v), 3) for v in np.percentile(near, [50, 2.5, 16, 84, 97.5])]; q['n'] = len(V[k][0]); q['chains_differ_sd'] = round(float(np.max(np.abs(a.mean(0)-b.mean(0))/a.std(0))), 2)
            json.dump(q, open(D+f'fit_{k}.json', 'w')); print(k, q['n'], {x: [q[x][0], q[x][1], q[x][4]] for x in ('phi', 'mu', 'tau', 'f_near', 'f_lost')}, 'd', q['chains_differ_sd'], flush=True)
