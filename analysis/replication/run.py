"""usage (in the work folder): run.py setup | select <min amplitude> | power | test"""
import sys, os, shutil, glob, json; sys.path[:0] = ['v2', '.']
import numpy as np, pandas as pd; from multiprocessing import Pool
A = __file__.replace('\\', '/').rsplit('/', 2)[0]+'/'; cmd = sys.argv[1] if len(sys.argv) > 1 else ''
def simp(a):
    """p-value of the first test for one simulated star"""
    import blind as B
    tic, on, s, fx = a; t, _, e, P, _ = B.sectors(tic); o = B.orbit(B.S.loc[tic].gaia2, P); fw, m, sr, g = fx; r = np.random.default_rng([int(tic) % 2**31, s]); y = g*e*r.standard_normal(len(t)); i = np.argsort(t)
    if r.random() < fw: y[i] += 10**r.normal(m, sr)*np.cumsum(np.sqrt(np.diff(t[i]/365.25, prepend=t[i][0]/365.25))*r.standard_normal(len(t)))
    if on: y = y+r.normal(1, .1)*(1 if o['signed'] or r.random() < .5 else -1)*o['pred']*B.kep(t, o['Porb'], o['ecc'], o['tp'], o['om'])[0]
    B.sectors = lambda _, x=(t, y, e, P, None): x; q = B.test(tic, N=1000)['p']; del B.sectors; import importlib; importlib.reload(B); return q
def info(tic):
    """eligibility only: number of sectors and expected error on k; k itself is not computed"""
    import blind as B
    r = B.sectors(tic)
    if r is None: return None
    t, y, e, P, _ = r; o = B.orbit(B.S.loc[tic].gaia2, P); d = dict(tic=tic, n=len(t), err=float(np.median(e)) if len(t) else np.nan)
    if o is None or len(t) < 6: return dict(d, elig=False, type=o['type'] if o else '')
    w = 1/e; x = (t-2500)/1000; h = B.proj(np.c_[np.ones_like(t), x], w, o['pred']*B.kep(t, o['Porb'], o['ecc'], o['tp'], o['om']))[0]; return dict(d, ek=1/np.sqrt(h@h), elig=bool(1/np.sqrt(h@h) <= .5), type=o['type'])
def full(tic):
    import blind as B
    return B.test(tic)
if __name__ == '__main__':
    if cmd == 'setup':
        os.makedirs('v2/lc', exist_ok=True); os.makedirs('tess', exist_ok=True); [shutil.copy(f, 'v2') for f in glob.glob(A+'scripts/*.py')+glob.glob(A+'inputs/*.*')]; shutil.copy(A+'scripts/clock.py', '.')
        x = open('v2/timing.py').read(); y = x.replace('e=float(3e-4); df=np.linspace(-e,e,12001)', 'e=float(1.2e-3); df=np.linspace(-e,e,48001)'); assert x != y; open('v2/timing.py', 'w').write(y)
        s = pd.read_csv('sample.csv', dtype=str); s = s[s.nsec.astype(int) >= 4]; s.assign(Period='', A='', Vmagmin=s.v, gaia2=s.source_id)[['Name', 'src', 'ra', 'dec', 'Period', 'Vmagmin', 'A', 'TIC', 'Tmag', 'gaia2']].to_csv('v2/stars.csv', index=False)
        o = pd.read_csv('orb.csv', dtype=str); o.to_csv('v2/orb.csv', index=False); open('list.txt', 'w').write('\n'.join(s.TIC)); open('v2/seen.txt', 'w').write(''); print(len(s), 'stars to download')
    if cmd == 'select':
        p = pd.read_csv('period.csv', dtype={'tic': str}).set_index('tic'); s = pd.read_csv('v2/stars.csv', dtype=str); s['Period'] = s.TIC.map(p.P); s['A'] = s.TIC.map(p.A); s.to_csv('v2/stars.csv', index=False)
        k = s[s.Period.between(.4, 8) & (s.A >= float(sys.argv[2]))].TIC; os.makedirs('all2', exist_ok=True); [shutil.move(f, 'all2') for f in glob.glob('v2/lc2/*.npz')] if not glob.glob('all2/*.npz') else [os.remove(f) for f in glob.glob('v2/lc2/*.npz')]
        [shutil.copy(f'all2/{t}.npz', 'v2/lc2') for t in k if os.path.exists(f'all2/{t}.npz')]; print('with a period', s.Period.notna().sum(), 'selected', len(k))
    if cmd in ('power', 'test'):
        keep = {f[:-4] for f in os.listdir('v2/lc2')}; T = [f[:-4] for f in os.listdir('v2/toc') if f[:-4] in keep]
        with Pool(6) as Q:
            I = pd.DataFrame([x for x in Q.map(info, T, chunksize=4) if x]); E = list(I[I.elig].tic); print('timed', len(I), 'eligible', len(E), I[I.elig].type.value_counts().to_dict(), 'sectors', I[I.elig].n.median(), 'median expected error of k', I[I.elig].ek.median().round(2))
            import blind as B
            if cmd == 'power':
                z = json.load(open(A+'population/controls.json')); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
                for on in (True, False): R = np.array(Q.map(simp, [(t, on, s, fx) for s in range(40) for t in E], chunksize=10)).reshape(40, len(E)); f = np.array([B.fisher(r) for r in R]); print('signal' if on else 'no signal', 'passes', (f < .05).mean(), 'median p', f'{np.median(f):.2g}')
            else:
                R = pd.DataFrame([x for x in Q.map(full, T, chunksize=4) if x and x.get('Porb')]); R.to_csv('blind_new.csv', index=False); e = R[R.elig].sort_values('p'); print(e[['Name', 'type', 'Prot', 'Porb', 'n', 'med_err', 'pred', 'k', 'ek', 'chi0', 'chi1', 'p']].round(3).to_string()); f = B.fisher(e.p)
                print(f'PRIMARY n={len(e)} Fisher p={f:.3g}', 'PASSED' if f < .05 else 'NOT PASSED', '| median |k|', e.k.abs().median().round(2), '| p without one star:', f'{min(B.fisher(e.p.drop(i)) for i in e.index):.2g}-{max(B.fisher(e.p.drop(i)) for i in e.index):.2g}'); v = e[e.signed.astype(bool)]; print('orbits with velocities: k > 0 in', (v.k > 0).sum(), 'of', len(v), '| with |k| > 2 errors:', ((v.k > 0) & (v.k > 2*v.ek)).sum(), 'positive,', (v.k < -2*v.ek).sum(), 'negative')
                old = pd.read_csv(A+'blind.csv'); print('old and new together', len(e)+old.elig.sum(), f'p={B.fisher(np.r_[e.p, old[old.elig].p]):.3g}')
