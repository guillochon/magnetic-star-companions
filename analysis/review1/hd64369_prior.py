"""Period of HD 64369 when the rotation period may drift as in the control stars. Reads the table of hd64369_drift.py. usage: hd64369_prior.py <hd.log>"""
import sys, re, os, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__))+'/'; c = pd.read_csv(H+'../curv.csv')
c = c[(c.nss.astype(str) == 'False') & (c.ruwe < 1.2)]; v, s = c.PdotP_Myr.values*1e-6, c.e_PdotP_Myr.values*1e-6; print(len(c), 'controls')
def L(w, v=v, s=s): t = s*s+w*w; return .5*np.sum(np.log(t)+v*v/t)
m = abs(v/s) < 4; W = np.logspace(-8, -4.5, 400)
for nm, vv, ss in (('all controls', v, s), ('without the two above 4 sigma', v[m], s[m]), ('the 20 best measured', v[np.argsort(s)[:20]], s[np.argsort(s)[:20]])):
    q = np.array([L(w, vv, ss) for w in W]); print(f'{nm}: {len(vv)} stars, median error {np.median(ss):.1e}, intrinsic scatter of Pdot/P {W[q.argmin()]:.1e}, 95% upper {W[np.where(q-q.min() < 1.92)[0][-1]]:.1e} /yr')
R = [[float(x) for x in re.findall(r'[-+]?\d+\.?\d*(?:e[-+]\d+)?', l.replace('chi2', 'chi').replace('M2', 'M'))] for l in open(sys.argv[1]) if l.startswith('quad')]
# columns: quad, walk, k, P, chi2, ast, time, e, i, a1 (preceded by the 1 of its name), M2, Pdot/P
N = {r[3]: (r[4], r[-2]) for r in R if r[0] == 0 and r[1] == 0}; Q = {r[3]: (r[4], r[-2], r[-1]) for r in R if r[0] == 1}; P = np.array(sorted(p for p in N if p > 4000))
for w in (0, 1e-7, 3e-7, 5e-7, 7e-7, 1.2e-6):
    x = []
    for p in P:
        d = Q[p][2]; sd2 = d*d/max(N[p][0]-Q[p][0], 1e-3); x.append(Q[p][0]+d*d/(sd2+w*w)+np.log(1+w*w/sd2))
    x = np.array(x); g = np.linspace(P[0], P[-1], 6000); y = np.interp(np.log(g), np.log(P), x); a = g[y < y.min()+1]; b = g[y < y.min()+4]
    f = lambda q: '%.0f-%s d (%.0f-%s yr)' % (q[0], '%.0f' % q[-1] if q[-1] < P[-1] else 'none', q[0]/365.25, '%.0f' % (q[-1]/365.25) if q[-1] < P[-1] else 'none'); print('drift scatter %.0e /yr: best %.0f d, 1 sigma %s, 2 sigma %s' % (w, g[y.argmin()], f(a), f(b)), [round(float(u-x.min()), 1) for u in x])
