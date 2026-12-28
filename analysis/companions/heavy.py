"""Exploratory: k from five or more sectors, and from the DR4 velocity orbit, for the four stars whose companion is too heavy for a single main-sequence star."""
import os, sys, numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; AU = 499.004784
O = pd.concat([pd.read_csv(A+f, dtype={'source_id': str}) for f in ('inputs/orb.csv', 'replication/orb.csv')]).drop_duplicates(['source_id', 'solution_type']); T = pd.read_csv(A+'companions/timing.csv', dtype={'tic': str, 'source_id': str})
def sectors(tic):
    for r in ('late/timing/', 'replication/timing/', 'timing/'):
        if os.path.exists(A+r+tic+'.csv'): d = pd.read_csv(A+r+tic+'.csv'); break
    print('  from', r); d = d[(d.sc > .6) & (d.sc < 1.6) & d.src.isin(['P', 'Q'])]; hp = d.pivot_table(index=['sec', 'src'], columns='half', values='oc'); fl = ((hp[0]-hp[1]).abs().dropna()/2).median() if {0, 1} <= set(hp.columns) else 0
    g = d.groupby(['sec', 'src']).agg(t=('t', 'mean'), oc=('oc', 'mean'), e=('e', 'mean'), n=('e', 'size')).reset_index(); g['e'] /= np.sqrt(g.n); p = g.pivot(index='sec', columns='src', values='oc')
    if {'P', 'Q'} <= set(p.columns):  # the rejection rule of blind.py
        q = (p.P-p.Q).dropna(); mad = 1.4826*np.median(abs(q-q.median())) if len(q) >= 4 else np.inf; bad = q.index[abs(q-q.median()) > 5*mad]; g = g[~g.sec.isin(bad)]; print('  rejected sectors', list(bad), 'P-Q', q.round(0).to_dict())
    m = g.groupby('sec').agg(t=('t', 'mean'), oc=('oc', 'mean'), e=('e', 'mean')); return m.index.values, m.t.values, m.oc.values, np.maximum(m.e.values, fl)
def unit(t, P, e, tp, om):
    M = 2*np.pi*(((t-tp)/P) % 1); E = M+e*np.sin(M)
    for _ in range(60): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); return (1-e*e)/(1+e*np.cos(nu))*np.sin(nu+om)
def fit(t, y, s, o):
    amp = o.semi_major_axis/o.parallax*AU*np.sin(np.radians(o.inclination)); X = np.c_[np.ones_like(t), (t-t.mean())/1000, amp*unit(t, o.period, o.eccentricity, o.t_periastron+936.875, np.radians(o.arg_periastron))]/s[:, None]; C = np.linalg.inv(X.T@X); c = C@X.T@(y/s); return c[2], np.sqrt(C[2, 2]), ((y/s-X@c)**2).sum(), len(t)-3
import companions as Cm, json
KRV = {}
Cm.N = 20000; RS = Cm.load()
for n in ('HD 69193', 'HD 307699', 'Renson 640', 'Renson 25844'):
    r = T[T.Name == n].iloc[0]; q = O[O.source_id == r.source_id]; o = q[q.solution_type == 'Orbital'].iloc[0]; print(n); sec, t, y, s = sectors(r.tic); k, ek, c, dof = fit(t, y, s, o); print('  sectors', list(sec), 'errors', s.round(0)); print(f'  k {k:.2f} +- {ek:.2f}  chi2 {c:.2f} for {dof}')
    if len(t) > 4:
        j = [fit(np.delete(t, i), np.delete(y, i), np.delete(s, i), o)[:2] for i in range(len(t))]; print('  leave one out:', '  '.join(f'{a:.2f}+-{b:.2f}' for a, b in j))
        rng = np.random.default_rng(1); kk = []
        for _ in range(3000):
            p = o.copy(); p['period'] += o.period_error*rng.normal(); p['eccentricity'] = np.clip(p.eccentricity+o.eccentricity_error*rng.normal(), 0, .97); p['t_periastron'] += o.t_periastron_error*rng.normal(); p['arg_periastron'] += o.arg_periastron_error*rng.normal(); kk.append(fit(t, y+s*rng.normal(size=len(t)), s, p)[0])
        print('  with orbit errors (no correlations): |k| %.2f (%.2f-%.2f)' % tuple(np.percentile(np.abs(kk), [50, 16, 84])))
    for _, b in q[q.solution_type.isin(['SB1', 'AstroSpectroSB1'])].iterrows():
        a1 = b.semi_amplitude_primary*b.period*86400*np.sqrt(1-b.eccentricity**2)/2/np.pi/1.495978707e8; ph = o.semi_major_axis/o.parallax*np.sin(np.radians(o.inclination)); print(f'  velocities: K1 {b.semi_amplitude_primary:.2f} +- {b.semi_amplitude_primary_error:.2f} km/s, a1 sin i {a1:.3f} au, photocenter {ph:.3f} au, k_RV {a1/ph:.2f} +- {a1/ph*b.semi_amplitude_primary_error/b.semi_amplitude_primary:.2f}, omega {b.arg_periastron:.0f} against {o.arg_periastron:.0f}, sig {b.significance:.1f}, gof {b.gof:.1f}')
    v = pd.read_csv(A+f'companions/velocities/{r.source_id}_EPOCH_PARAMETERS_RVS_SINGLE.csv'); v = v[v.rv_validity_flag.astype(str).str.lower().eq('true') & v.radial_velocity.notna()]; tv = v.obs_time_rv.values+2455197.5-2457000; K = 2*np.pi*o.semi_major_axis/o.parallax*np.sin(np.radians(o.inclination))/np.sqrt(1-o.eccentricity**2)/o.period*1.495978707e8/86400
    M = 2*np.pi*(((tv-o.t_periastron-936.875)/o.period) % 1); E = M+0; e = o.eccentricity
    for _ in range(60): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); u = np.cos(nu+np.radians(o.arg_periastron))+e*np.cos(np.radians(o.arg_periastron)); y, s = v.radial_velocity.values, v.radial_velocity_error.values; w = np.ones(len(y), bool)
    for _ in range(4):
        X = np.c_[np.ones(w.sum()), K*u[w]]/s[w, None]; Ci = np.linalg.inv(X.T@X); c = Ci@X.T@(y[w]/s[w]); res = (y-c[0]-c[1]*K*u)/s; f = max(1, np.sqrt((res[w]**2).sum()/(w.sum()-2))); w = abs(res) < 4*f
    print(f'  epoch velocities: {w.sum()} of {len(y)} used, median error {np.median(s):.1f} km/s, K for k=1 {K:.1f} km/s, k_RV {c[1]:.2f} +- {np.sqrt(Ci[1, 1])*f:.2f}, chi {f:.2f}, vbroad {v.vbroad.median():.0f}')
    hr = 2*np.pi*tv/float(r.Prot); X = np.c_[np.ones(len(y)), K*u, np.cos(hr), np.sin(hr), np.cos(2*hr), np.sin(2*hr)]/s[:, None]; Ci = np.linalg.inv(X.T@X); c = Ci@X.T@(y/s); f = max(1, np.sqrt(((y/s-X@c)**2).sum()/(len(y)-6))); KRV[n] = [c[1], np.sqrt(Ci[1, 1])*f, k]; print(f'  the same with two harmonics of the rotation: k_RV {c[1]:.2f} +- {KRV[n][1]:.2f}, chi {f:.2f}')
    x = RS[RS.Name == n].iloc[0]; z = Cm.solve(x); print(f"  |k| with full orbit errors {z['k']:.2f} ({z['k16']:.2f}-{z['k84']:.2f})"); print(f'  M1 {x.M1:.2f} (-{x.M1lo:.2f} +{x.M1hi:.2f}, {x.M1src}), DR4 companion range {x.m2_lower}-{x.m2_upper}, G {x.phot_g_mean_mag:.2f}, Gabs {x.MG-x.AG:.2f}')
    for h in Cm.KINDS:
        if z[h+' share'] >= .01: print(f"   {h:12s} in {z[h+' share']:.2f} of draws  M2 {z[h+' m']:.2f} ({z[h+' m16']:.2f}-{z[h+' m84']:.2f})  light {z[h+' b']:.3f}  k {z[h+' k']:.2f}  p {z[h+' p']:.4f}")
json.dump(KRV, open(A+'companions/heavy_krv.json', 'w'))
