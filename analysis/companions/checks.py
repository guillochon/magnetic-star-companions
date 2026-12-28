"""Checks of companions.py. usage: checks.py variants <part 0-2>|all|inject <part 0-3>"""
import sys, numpy as np, pandas as pd, ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
import companions as C
from companions import *
def left(o): return ''.join('FBNfb'[i] for i, n in enumerate(KINDS) if o[n+' p'] >= .0027)
if __name__ == '__main__':
    w = sys.argv[1]; r = load(); e = r[(r.elig.astype(str) == 'True') & (r.chi1 <= 3)]
    if w == 'variants':
        C.N = 6000; V = {'base': {}, 'ek x1.5': dict(eks=1.5), 'M1 -15%': dict(m1fac=.85), 'M1 +15%': dict(m1fac=1.15), 'AG -0.2': dict(dAG=-.2), 'AG +0.2': dict(dAG=.2), 'seed 2': dict(seed=2)}
        V = dict(list(V.items())[int(sys.argv[2])::3]); T = pd.DataFrame({k: [left(solve(x, **v)) for _, x in e.iterrows()] for k, v in V.items()}, index=e.Name); print('kinds left: F faint star, B bright star, N no light, f faint pair, b bright pair'); print(T.to_string())
    if w == 'inject':
        C.N = 2500; part = int(sys.argv[2]); rng = np.random.default_rng(3+part); n = 0; bad = dict.fromkeys(KINDS, 0); tot = dict.fromkeys(KINDS, 0); cand = dict.fromkeys(KINDS, 0)
        for _, x in e.iterrows():
            for j in range(3):
                for kd, q, nn in (('faint star', rng.uniform(.2, .5), 1), ('bright star', rng.uniform(.65, .95), 1), ('no light', rng.uniform(.2, .9), 0), ('faint pair', rng.uniform(.15, .4), 2)):
                    m1 = x.M1*(1+.1*rng.normal()); m = q*m1; mg = x.MG-x.AG; a, k, M2, b = model(np.array([m1]), np.array([mg]), x.Porb, np.array([m]), nn, np.array([.3*rng.normal()]))
                    if a[0] <= 0: continue
                    y = x.copy(); y['inj'] = True; y['a0'] = a[0]*x.plx+x.a0_err*rng.normal(); y['k'] = k[0]+x.ek*rng.normal(); 
                    if y.a0 <= 0 or y.k <= 0: continue
                    o = solve(y, seed=10*part+j); tot[kd] += 1; bad[kd] += o[kd+' p'] < .0027; cand[kd] += verdict(o, y) == 'CANDIDATE'
        for kd in tot:
            if tot[kd]: print(f'{kd:12s} injected {tot[kd]:4d}  true kind wrongly excluded {bad[kd]:3d}  called a candidate {cand[kd]:3d}')
    if w == 'all':
        C.N = 4000; R = []
        for _, x in r.iterrows():
            a0, M1, MG, dm, z = draws(x, 1); s1 = roots(a0, M1, MG, x.Porb, 1, dm); s2 = roots(a0, M1, MG, x.Porb, 2, dm); d = roots(a0, M1, MG, x.Porb, 0, dm)[0][1]
            R.append((x.Name, x.source_id, x.type, x.elig, x.Porb, x.ecc, x.sig, x.M1, x.M1src, x.a0/x.plx, np.nanmedian(d), *np.nanpercentile(d, [16, 84]), np.isfinite(s1[0][0]).mean(), np.isfinite(s2[0][0]).mean(), x.k, x.ek, x.m2_lower, x.m2_upper, x.fluxratio_upper))
        R = pd.DataFrame(R, columns='Name source_id type elig Porb ecc sig M1 M1src a0_au dark_m dark_lo dark_hi single_ok pair_ok k ek G_m2lo G_m2up G_fr_up'.split()); R.to_csv(H+'astrometry_only.csv', index=False)
        print('stars', len(R), 'single main-sequence companion in <1% of draws:', (R.single_ok < .01).sum(), ' <5%:', (R.single_ok < .05).sum()); print(R[R.single_ok < .05].sort_values('dark_m').drop(columns='source_id').round(3).to_string()); print('dark mass quantiles', R.dark_m.quantile([.1, .25, .5, .75, .9]).round(2).to_dict())
