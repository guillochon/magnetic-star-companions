"""The two checks of PLAN.md. No orbit is used."""
import os, glob, sys, numpy as np, pandas as pd
A = os.path.dirname(os.path.abspath(__file__)).replace('\\', '/')+'/../'; r = []
for f in glob.glob('both/v2/toc/*.csv'):
    d = pd.read_csv(f); d = d[(d.sec >= 100) & d.src.isin(['P', 'Q'])]; g = d.groupby(['sec', 'src']).agg(oc=('oc', 'mean'), e=('e', 'mean'), n=('e', 'size'), sc=('sc', 'mean')).reset_index()
    for s, q in g.groupby('sec'):
        if len(q) == 2: a, b = q[q.src == 'P'].iloc[0], q[q.src == 'Q'].iloc[0]; r.append((os.path.basename(f)[:-4], s, b.oc-a.oc, np.hypot(a.e/np.sqrt(a.n), b.e/np.sqrt(b.n)), b.sc/a.sc))
r = pd.DataFrame(r, columns='tic sec cutout_minus_spoc err scale'.split()); print(r.round(2).to_string()); print('1. median offset', r.cutout_minus_spoc.median().round(1), 's; robust scatter / error', (1.4826*np.median(abs(r.cutout_minus_spoc)/r.err)).round(2))
sys.path[:0] = ['prod/v2', 'prod']; os.environ['AP_ROOT'] = 'root'
def sectors(p):
    d = pd.read_csv(p); d = d[(d.sc > .6) & (d.sc < 1.6) & d.src.isin(['P', 'Q'])]; h = d.pivot_table(index=['sec', 'src'], columns='half', values='oc'); hd = ((h[0]-h[1]).abs().dropna()/2).median() if {0, 1} <= set(h.columns) else 0
    g = d.groupby(['sec', 'src']).agg(t=('t', 'mean'), oc=('oc', 'mean'), e=('e', 'mean'), n=('e', 'size')).reset_index(); g['e'] /= np.sqrt(g.n); m = g.groupby('sec').agg(t=('t', 'mean'), oc=('oc', 'mean'), e=('e', 'mean')); return m.t.values, m.oc.values, np.maximum(m.e.values, hd)
st = pd.read_csv('prod/v2/stars.csv', dtype=str).set_index('TIC'); c = pd.read_csv(A+'late/sectors_control.csv', dtype={'tic': str}); o = []
for t in c.tic:
    p = f'prod/v2/toc/{t}.csv'
    if not os.path.exists(p) or t not in set(pd.read_csv(A+'ctrl.csv', dtype={'tic': str}).tic): continue
    x, y, e = sectors(p); m = x < 4060; X = np.c_[np.ones(len(x)), (x-2500)/1000]; V = np.linalg.inv((X[m]/e[m, None]**2).T@X[m]); b = V@(X[m]/e[m, None]**2).T@y[m]; s = np.sqrt(((y[m]-X[m]@b)**2/e[m]**2).sum()/max(1, m.sum()-2))
    for i in np.where(~m)[0]: o.append((st.Name[t], x[i], y[i]-X[i]@b, np.hypot(e[i], np.sqrt(X[i]@V@X[i])), s))
o = pd.DataFrame(o, columns='Name t late_minus_prediction err early_scatter'.split()); o['z'] = o.late_minus_prediction/o.err; print(o.round(1).to_string()); w = o.groupby('Name').agg(r=('late_minus_prediction', 'mean'), e=('err', 'median')); print('2. stars', len(w), 'median residual', w.r.median().round(1), 's, median error', w.e.median().round(1), 'median |z|', o.z.abs().median().round(2))
