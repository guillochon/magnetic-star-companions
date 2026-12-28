"""The joint fit of ../population for all stars, old and new, with the same model. usage: AP_ROOT=<merged root> fitall.py [variant ...] ; writes fit_*.json here or to the folder FIT_OUT"""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'population'))
from popfit import *
from scipy.special import ndtr
def job(a): return mcmc(*a)
if __name__ == '__main__':
    D = os.path.dirname(os.path.abspath(__file__))+'/'; old = {str(b) for b in pd.read_csv(D+'../blind.csv').tic} | {str(b) for b in pd.read_csv(D+'../new9/blind9.csv').tic}; new = np.array([b.tic not in old for b in ORB]); el = np.array([str(b.elig) == 'True' for b in ORB]); nm = np.array([b.Name for b in ORB]); print(len(ORB), 'stars', new.sum(), 'new', len(CT), 'controls', flush=True)
    with Pool(6) as Q:
        C = stack(Q.map(ctab, [(c, False) for c in CT])); z = stack(Q.map(otab, [(b, '', False) for b in ORB], chunksize=2)); m = lambda k: tuple(x[k] for x in z); r = np.random.default_rng(5)
        V = {'all': m(np.ones(len(ORB), bool)), 'without_HD_63204_HD_210071': m(~np.isin(nm, ['HD 63204', 'HD 210071'])), 'new_stars': m(new), 'outside_first_test': m(~(el & ~new)), 'first_test': m(el & ~new)}
        for q in range(3): j = r.permutation(len(ORB)); V[f'swapped_orbits_{q+1}'] = stack(Q.map(swaptab, [(ORB[i], ORB[j[i]]) for i in range(len(ORB)) if i != j[i]], chunksize=2))
        # added after seeing the result: without the two stars of the earlier note and the two new stars with |k| near 2
        V['without_four_stars'] = m(~np.isin(nm, ['HD 63204', 'HD 210071', 'Renson 35520', 'Renson 51500'])); ks = sys.argv[1:] or list(V)
        for g in range(0, len(ks), 3):
            out = Q.map(job, [((*V[k], *C), s) for k in ks[g:g+3] for s in (0, 1)], chunksize=1)
            for i, k in enumerate(ks[g:g+3]):
                a, b = out[2*i:2*i+2]; c = np.concatenate([a, b]); q = summ(c); near = (1-c[:, 8])*c[:, 0]*(ndtr((1.5-c[:, 1])/c[:, 2])-ndtr((.5-c[:, 1])/c[:, 2])); q['f_near'] = [round(float(v), 3) for v in np.percentile(near, [50, 2.5, 16, 84, 97.5])]; q['n'] = len(V[k][0]); q['chains_differ_sd'] = round(float(np.max(np.abs(a.mean(0)-b.mean(0))/a.std(0))), 2)
                json.dump(q, open(os.environ.get('FIT_OUT', D).rstrip('/')+f'/fit_{k}.json', 'w')); print(k, q['n'], {x: [q[x][0], q[x][1], q[x][4]] for x in ('phi', 'mu', 'tau', 'f_near', 'f_lost')}, 'd', q['chains_differ_sd'], flush=True)
