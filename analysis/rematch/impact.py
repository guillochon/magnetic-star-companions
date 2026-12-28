"""What the position match changes. usage: impact.py <folder with orb.csv, acc.csv from DR4 for all matched ids>"""
import sys, os, numpy as np, pandas as pd
from scipy.stats import fisher_exact
A = __file__.replace('\\', '/').rsplit('/', 2)[0] + '/'; R = lambda f: pd.read_csv(f, dtype={'source_id': str, 'tic': str, 'TIC': str, 'dr2_id': str}, low_memory=False)
m = R(A+'rematch/match.csv').set_index('TIC'); c0 = R(A+'ctrl.csv'); D = {'old': (R(A+'inputs/orb.csv'), R(A+'inputs/acc.csv'), m.dr2_id.where(m.old_in_dr4)), 'new': (R(sys.argv[1]+'/orb.csv'), R(sys.argv[1]+'/acc.csv'), m.source_id)}
ACC = ['AstroSpectroSB1', 'Orbital', 'SB1', 'SB2']; timed = {f[:-4] for f in os.listdir(A+'timing')}; ref = {}
for k, (o, a, i) in D.items():
    i = i.dropna(); orb, acc = set(i.index[i.isin(o.source_id)]), set(i.index[i.isin(a.source_id)]); nss = orb | acc; c = c0.set_index('tic').copy(); c['nss'] = c.index.isin(nss); c['ruwe'] = np.where(c.index.isin(m.index[m.status == 'same']) | (k == 'old'), c.ruwe, m.ruwe.astype(float).reindex(c.index))
    ctl = c[~c.nss & (c.ruwe < 1.2)]; g = ctl[ctl.err < 100]; b = c[c.nss & (c.err < 100)]; q = ctl[(ctl.n >= 5) & (ctl.span >= 3.8*365.25)]
    t = [[(g.p > .05).sum(), (g.p <= .05).sum()], [(b.p > .05).sum(), (b.p <= .05).sum()]]
    print(f'{k}: matched {len(i)} orbit {len(orb)} acceleration {len(acc)} either {len(nss)} timed with either {len(nss & timed)} | controls {len(ctl)}, err<100 s {len(g)} constant {t[0][0]}, non-single err<100 s {len(b)} constant {t[1][0]}, Fisher exact p {fisher_exact(t)[1]:.2g} | quadratic sample {len(q)}, above 4 sigma: {[(n, round(v**.5, 1)) for n, v in zip(q.Name, q.dcq) if v > 16]}'); ref[k] = (set(ctl.index), set(g.index), set(b.index), set(q.index))
for n, j in (('controls', 0), ('controls err<100', 1), ('non-single err<100', 2), ('quadratic', 3)): print(n, 'added', [c0.set_index('tic').Name[x] for x in ref['new'][j]-ref['old'][j]], 'removed', [c0.set_index('tic').Name[x] for x in ref['old'][j]-ref['new'][j]])
o = D['new'][0]; x = m[(~m.index.isin(D['old'][2][D['old'][2].isin(D['old'][0].source_id)].index)) & m.source_id.isin(o.source_id)]
y = o[o.source_id.isin(x.source_id)].merge(x.reset_index()[['TIC', 'Name', 'source_id']], on='source_id'); y['timed'] = y.TIC.isin(timed); y['accepted'] = y.solution_type.isin(ACC) & y.period.between(15, 3500)
print(y[['Name', 'solution_type', 'period', 'eccentricity', 'semi_major_axis', 'significance', 'timed', 'accepted']].round(3).to_string()); print(c0[c0.Name.isin(['HD 157644', 'HD 47144', 'HD 109809'])].to_string())
