"""Mass and light of the companions: which kinds of companion agree with a0 (Gaia) and |k| (timing). See PLAN.md. Run: python companions.py [ek_scale]"""
import sys, os, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__))+'/'; N = 20000; KINDS = ('faint star', 'bright star', 'no light', 'faint pair', 'bright pair')
_d = pd.read_csv(H+'dwarfs.csv').groupby('M').MG.mean(); LM, MGD = np.log10(_d.index.values), np.minimum.accumulate(_d.values)
def dwarf(m): return np.interp(np.log10(m), LM, MGD)
G = np.linspace(0, 1, 300)
def model(M1t, MGt, P, m, n, dmg):
    """photocenter orbit (au) and k for companion of n equal stars of mass m each; n=0: dark of mass m. MGt: absolute G of the whole system; M1t: mass that star would have if single"""
    M2 = m*max(n, 1); b = 0*m if n == 0 else np.minimum(n*10**(-.4*(dwarf(m)+dmg-MGt)), .999); M1 = M1t*(1-b)**.25
    B = M2/(M1+M2); return (P/365.25)**(2/3)*(M1+M2)**(1/3)*(B-b), B/(B-b), M2, b
def roots(a0, M1t, MGt, P, n, dmg):
    """lower and upper solution for M2 of a0: arrays (draw) of k, M2, b; nan where none"""
    lo, hi = np.log10(.01), np.log10(20. if n == 0 else 1.); g = 10**(lo+(hi-lo)*G)[None]; m = g*(np.ones_like(M1t) if n == 0 else M1t)[:, None]
    a, k, M2, b = model(M1t[:, None], MGt[:, None], P, m, n, dmg[:, None]); s = a-a0[:, None]; out = []
    if n: 
        neg = np.where(a <= 0, True, False); s = np.where(neg, -a0[:, None], s)
    for up in ((True,) if n == 0 else (True, False)):
        c = (s[:, :-1] < 0) & (s[:, 1:] >= 0) if up else (s[:, :-1] >= 0) & (s[:, 1:] < 0); ok = c.any(1); i = c.argmax(1); r = np.arange(len(a0)); f = s[r, i]/(s[r, i]-s[r, i+1]+1e-300)
        mm = m[r, i]+f*(m[r, i+1]-m[r, i]); _, kk, MM, bb = model(M1t, MGt, P, mm, n, dmg); bad = ~ok | (kk <= 0); out.append([np.where(bad, np.nan, x) for x in (kk, MM, bb)])
    return out
def draws(r, seed, m1fac=1., dAG=0.):
    q = np.random.default_rng(seed); z = q.normal(size=(5, N)); s = np.where(z[0] < 0, r.M1lo, r.M1hi)
    return (np.abs(r.a0+r.a0_err*z[1])/r.plx, np.maximum(m1fac*(r.M1+s*z[0]), .5), r.MG-r.AG-dAG+.15*z[2], .3*z[3], z[4])
O = pd.concat([pd.read_csv(H+f, dtype={'source_id': str}) for f in ('../inputs/orb.csv', '../replication/orb.csv')]).drop_duplicates(['source_id', 'solution_type']); O = O[O.solution_type == 'Orbital'].set_index('source_id'); AU = 499.004784
def sectors(tic):
    """one timing value per sector, as in ../scripts/blind.py"""
    f = [H+f'../{x}/{tic}.csv' for x in ('late/timing', 'replication/timing', 'timing')]; d = pd.read_csv([x for x in f if os.path.exists(x)][0]); d = d[(d.sc > .6) & (d.sc < 1.6) & d.src.isin(['P', 'Q'])]; hp = d.pivot_table(index=['sec', 'src'], columns='half', values='oc'); fl = ((hp[0]-hp[1]).abs().dropna()/2).median() if {0, 1} <= set(hp.columns) else 0
    g = d.groupby(['sec', 'src']).agg(t=('t', 'mean'), oc=('oc', 'mean'), e=('e', 'mean'), n=('e', 'size')).reset_index(); g['e'] /= np.sqrt(g.n); p = g.pivot(index='sec', columns='src', values='oc')
    if {'P', 'Q'} <= set(p.columns): q = (p.P-p.Q).dropna(); mad = 1.4826*np.median(abs(q-q.median())) if len(q) >= 4 else np.inf; g = g[~g.sec.isin(q.index[abs(q-q.median()) > 5*mad])]
    m = g.groupby('sec').agg(t=('t', 'mean'), oc=('oc', 'mean'), e=('e', 'mean')); return m.t.values, m.oc.values, np.maximum(m.e.values, np.nan_to_num(fl))
def cmat(s):
    v = np.array([float(x) for x in s.strip('"[](){}').split(',')]); n = int((1+np.sqrt(1+8*len(v)))/2); M = np.eye(n)
    for (i, j), x in zip([(i, j) for j in range(1, n) for i in range(j)], v): M[i, j] = M[j, i] = x
    return M
def kepler(t, P, e, tp, om):
    P, e, tp, om = [np.atleast_1d(x)[:, None] for x in (P, e, tp, om)]; M = 2*np.pi*(((t[None]-tp)/P) % 1); E = M+e*np.sin(M)
    for _ in range(40): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); return (1-e*e)/(1+e*np.cos(nu))*np.sin(nu+om)
def fitk(r, rng, n, eks=1.):
    """draws of a0 (mas) and |k| together: orbits from the DR4 errors and correlations, weighted by their fit to the timing"""
    q = O.loc[r.source_id]; c = ['semi_major_axis', 'arg_periastron', 'pos_ascending_node', 'inclination', 'eccentricity', 'period', 't_periastron']; w, V = np.linalg.eigh(cmat(q.correlations)[5:, 5:]); z = rng.standard_normal((n, 7)); z[0] = 0
    x = q[c].values.astype(float)+(z*np.sqrt(np.clip(w, 0, None)))@V.T*np.nan_to_num(q[[a+'_error' for a in c]].values.astype(float)); t, y, s = sectors(r.tic); s = s*eks; X = np.c_[np.ones(len(t)), (t-t.mean())/1000]/s[:, None]; Q, _ = np.linalg.qr(X); pr = lambda h: h-(h@Q)@Q.T
    h = pr(np.abs(x[:, :1])/q.parallax*AU*np.sin(np.radians(x[:, 3:4]))*kepler(t, np.clip(x[:, 5], 15, None), np.clip(abs(x[:, 4]), 0, .97), x[:, 6]+936.875, np.radians(x[:, 1]))/s); yy = pr((y/s)[None])[0]; hh = (h**2).sum(1); k = h@yy/hh; chi = yy@yy-k*k*hh
    g = np.exp(-.5*(chi-chi.min())); i = rng.choice(n, n, p=g/g.sum()); i[0] = 0; sg = np.sign(k[0]); return np.abs(x[i, 0]), sg*(k+rng.standard_normal(n)/np.sqrt(hh))[i], k[0], 1/np.sqrt(hh[0]), chi[0]/(len(t)-3), len(t), 1/(g**2).sum()*g.sum()**2
def solve(r, seed=1, eks=1., **kw):
    a0, M1, MG, dm, z = draws(r, seed, **kw); inj = 'inj' in r; kd = abs(r.k)+r.ek*eks*z
    if not inj: a, kd, *_ = fitk(r, np.random.default_rng(seed+100), N, eks); a0 = a/r.plx
    D = roots(a0, M1, MG, r.Porb, 0, dm); S1 = roots(a0, M1, MG, r.Porb, 1, dm); S2 = roots(a0, M1, MG, r.Porb, 2, dm); out = dict(Name=r.Name, M1=r.M1, a0_au=r.a0/r.plx, k=np.median(kd), k16=np.percentile(kd, 16), k84=np.percentile(kd, 84))
    for nm, (k, m, b) in zip(KINDS, S1[:1]+S1[1:]+D+S2):
        ok = np.isfinite(k); fr = ok.mean(); out[nm+' share'] = fr
        if fr < .01: out[nm+' p'] = 0.; continue
        x = k[ok]-kd[ok]; p = 2*min((x > 0).mean(), (x < 0).mean()); out.update({nm+' p': p, nm+' k': np.median(k[ok]), nm+' m': np.median(m[ok]), nm+' m16': np.percentile(m[ok], 16), nm+' m84': np.percentile(m[ok], 84), nm+' b': np.median(b[ok])})
    return out
def load():
    t = pd.read_csv(H+'timing.csv', dtype={'tic': str, 'source_id': str}); s = pd.read_csv(H+'gaia_dr4_photometry.csv', dtype={'source_id': str}); a = pd.read_csv(H+'gaia_dr3_parameters.csv', dtype={'source_id': str}); m = pd.read_csv(H+'gaia_dr4_masses.csv', dtype={'source_id': str})
    m = m[m.m1.notna()].drop_duplicates('source_id')[['source_id', 'm1', 'm1_lower', 'm1_upper', 'm2_lower', 'm2_upper', 'fluxratio_upper', 'm1_ref', 'combination_method']]
    r = t.merge(s.drop(columns=['parallax', 'ruwe']), on='source_id').merge(a, on='source_id', how='left').merge(m, on='source_id', how='left'); r['AG'] = r.ag_esphs.fillna(r.ag_gspphot).fillna(0.); r = r[r.a0.notna()].reset_index(drop=True); r['MG'] = r.phot_g_mean_mag+5*np.log10(r.plx/100)
    ok = r.m1.notna(); c = np.polyfit((r.MG-r.AG)[ok], np.log10(r.m1[ok]), 2); f = 10**np.polyval(c, r.MG-r.AG); r['M1src'] = np.where(ok, 'DR4', 'fit'); r['M1'] = r.m1.where(ok, f); r['M1lo'] = np.maximum(r.M1-r.m1_lower, .1*r.M1).where(ok, .15*f); r['M1hi'] = np.maximum(r.m1_upper-r.M1, .1*r.M1).where(ok, .15*f); r.attrs['sd'] = np.std(np.log10(r.m1[ok])-np.log10(f[ok])); return r
def verdict(o, r):
    x = [n for n in KINDS if o[n+' p'] < .0027]; good = r.chi1 <= 3; left = [n for n in KINDS if n not in x]
    if not good: return 'orbit does not fit the timing'
    if left == ['no light']: return 'CANDIDATE'
    return 'left: '+', '.join(left) if left else 'none fits'
if __name__ == '__main__':
    import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
    eks = float(sys.argv[1]) if len(sys.argv) > 1 else 1.; r = load(); print('stars', len(r), 'M1 from DR4', (r.M1src == 'DR4').sum(), 'scatter of the fit (dex) %.3f' % r.attrs['sd']); e = r[r.elig.astype(str) == 'True']; R = []
    for _, x in e.iterrows():
        o = solve(x, eks=eks); o['verdict'] = verdict(o, x); o['M1src'] = x.M1src; o['chi'] = x.chi1; R.append(o)
    R = pd.DataFrame(R)
    if eks == 1: R.to_csv(H+'companions.csv', index=False)
    print(R[['Name', 'M1', 'M1src', 'a0_au', 'k', 'k16', 'k84', 'chi', 'no light m']].round(2).to_string())
    for _, o in R.iterrows():
        print(f"\n{o.Name}: |k| {o.k:.2f} ({o.k16:.2f}-{o.k84:.2f})  ->  {o.verdict}")
        for n in KINDS:
            if o[n+' share'] >= .01: print(f"   {n:12s} in {o[n+' share']:.2f} of draws  M2 {o[n+' m']:.2f} ({o[n+' m16']:.2f}-{o[n+' m84']:.2f})  light {o[n+' b']:.3f}  k {o[n+' k']:.2f}  p {o[n+' p']:.4f}")
