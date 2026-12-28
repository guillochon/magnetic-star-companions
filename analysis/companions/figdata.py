"""Numbers for the companion table and figures: ../../paper/tab_companions.tex and figdata.json. Needs companions.csv. Names of stars from the Renson catalog: HIP or TYC numbers from the TESS Input Catalog at MAST."""
import json, os, numpy as np, pandas as pd
import companions as C
H = C.H; R = pd.read_csv(H+'companions.csv').set_index('Name'); r = C.load().set_index('Name', drop=False)
ALIAS = {'Renson 35520': 'TYC 9244-433-1', 'Renson 51500': 'TYC 2660-164-1', 'Renson 57500': 'HIP 107525', 'Renson 640': 'HIP 2418', 'Renson 25844': 'HIP 50787'}
FAINT = ['J192135.14+440302.4', 'HD 53695', 'HD 63728', 'BD-14 1598', 'HD 82917', 'HD 213871', 'BD-21 2641', 'HD 151199']; BRIGHT = ['Renson 35520', 'Renson 51500']; HEAVY = ['Renson 640', 'Renson 25844', 'HD 69193', 'HD 307699']
def amrf(x, m1): return x.a0/x.plx*(x.Porb/365.25)**(-2/3)*m1**(-1/3)
if __name__ == '__main__':
    good = R[R.chi <= 3]; und = [n for n in good.index if n not in FAINT+BRIGHT+HEAVY]; out = []; rows = []; hv = []; KRV = json.load(open(H+'heavy_krv.json'))
    fm = lambda o, k: f"{o[k+' m']:.2f} ({o[k+' m16']:.2f}--{o[k+' m84']:.2f})" if o.get(k+' share', 0) >= .01 else r'\ldots'
    def pval(o, k): p = o[k+' p']; return r'$<0.001$' if p < .001 else f'{p:.3f}' if p < .1 else f'{p:.2f}'
    for grp, ns in (('faint', FAINT), ('bright', BRIGHT), ('undecided', und), ('heavy', HEAVY)):
        for n in sorted(ns, key=lambda n: (R if n in R.index else r).loc[n].get('k84', 0)-(R if n in R.index else r).loc[n].get('k16', 0)):
            x = r.loc[n]; o = R.loc[n] if n in R.index else pd.Series(C.solve(x)); q = np.random.default_rng(5); z = q.normal(size=(2, 4000)); m = np.maximum(x.M1+np.where(z[0] < 0, x.M1lo, x.M1hi)*z[0], .5); a = amrf(x, m)*(1+x.a0_err/x.a0*z[1]); al = ALIAS.get(n, n)
            out.append(dict(name=al, group=grp, A=float(np.median(a)), Alo=float(np.percentile(a, 16)), Ahi=float(np.percentile(a, 84)), k=float(o.k), klo=float(o.k16), khi=float(o.k84), M1=float(x.M1)))
            if grp == 'heavy': hv.append(f"{al} & {x.M1:.1f} & {x.Porb:.0f} & {x.ecc:.2f} & {fm(o, 'no light')} & {fm(o, 'faint pair')} & {o.k:.2f} ({o.k16:.2f}--{o.k84:.2f}) & ${np.sign(KRV[n][0]*KRV[n][2])*abs(KRV[n][0]):.2f}\\pm{KRV[n][1]:.2f}$ \\\\"); continue
            f, b = (o['faint star share'] >= .01, o['bright star share'] >= .01); rows.append(f"{al.replace('BD-', 'BD$-$')} & {x.M1:.1f} & {x.Porb:.0f} & {o.k:.2f} ({o.k16:.2f}--{o.k84:.2f}) & {fm(o, 'faint star')} & {pval(o, 'faint star')} & {fm(o, 'bright star')} & {pval(o, 'bright star')} & {fm(o, 'no light')} \\\\")
        if grp != 'heavy': rows.append(r'\midrule')
    head = r'''\begin{tabular}{lcccccccc}
\toprule
Star & $M_1$ & $P_{\rm orb}$ & $|k|$ & \multicolumn{2}{c}{Faint star} & \multicolumn{2}{c}{Bright star} & No light \\
 & ($M_\odot$) & (d) & (timing) & $M_2$ ($M_\odot$) & $p$ & $M_2$ ($M_\odot$) & $p$ & $M_2$ ($M_\odot$) \\
\midrule
'''
    open(H+'../../paper/tab_companions.tex', 'w', newline='\n').write(head+'\n'.join(rows[:-1])+'\n\\bottomrule\n\\end{tabular}\n')
    open(H+'../../paper/tab_heavy.tex', 'w', newline='\n').write(r'''\begin{tabular}{lccccccc}
\toprule
Star & $M_1$ & $P_{\rm orb}$ & $e$ & $M_2$, no light & $M_2$, close pair & $|k|$ & $k_{\rm RV}$ \\
 & ($M_\odot$) & (d) & & ($M_\odot$) & ($M_\odot$) & (timing) & (velocity) \\
\midrule
'''+'\n'.join(hv)+'\n\\bottomrule\n\\end{tabular}\n')
    # loci of (A, |k|) for main-sequence companions of a main-sequence primary, single and close pairs
    L = {}; g = np.linspace(-1.05, .7, 200); pf = np.polyfit(g, C.dwarf(10**g), 6); dw = lambda m: np.polyval(pf, np.log10(m))  # smooth, for the drawn curves only
    for m1 in (2., 2.5, 3.2):
        for n in (1, 2):
            q = np.linspace(.03, .98, 400); m = q*m1; l1 = 10**(-.4*dw(m1)); l2 = n*10**(-.4*dw(m)); b = l2/(l1+l2); M2 = n*m; B = M2/(m1+M2); L[f'{m1}_{n}'] = dict(q=q.tolist(), A=((1+M2/m1)**(1/3)*(B-b)).tolist(), k=np.where(B > b, B/np.maximum(B-b, 1e-9), np.nan).tolist())
    # orbit curves and data of the two heavy stars
    D = {}
    for n in ('Renson 640', 'Renson 25844'):
        x = r.loc[n]; q = C.O.loc[x.source_id]; t, y, s = C.sectors(x.tic); amp = q.semi_major_axis/q.parallax*C.AU*np.sin(np.radians(q.inclination)); a = (q.period, q.eccentricity, q.t_periastron+936.875, np.radians(q.arg_periastron)); X = np.c_[np.ones(len(t)), (t-t.mean())/1000, amp*C.kepler(t, *a)[0]]; W = X/s[:, None]; c = np.linalg.lstsq(W, y/s, rcond=None)[0]; sg = np.sign(c[2])
        X2 = X[:, :2]/s[:, None]; c2 = np.linalg.lstsq(X2, (y-sg*X[:, 2])/s, rcond=None)[0]; g = np.linspace(min(t.min(), 700)-60, t.max()+60, 500)
        v = pd.read_csv(H+f'velocities/{x.source_id}_EPOCH_PARAMETERS_RVS_SINGLE.csv'); v = v[v.rv_validity_flag.astype(str).str.lower().eq('true') & v.radial_velocity.notna()]; tv = v.obs_time_rv.values+2455197.5-2457000; e, om = a[1], a[3]; K = 2*np.pi*amp*299792.458/np.sqrt(1-e*e)/q.period/86400
        def rv(tt):
            M = 2*np.pi*(((tt-a[2])/a[0]) % 1); E = M+0
            for _ in range(60): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
            nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); return sg*K*(np.cos(nu+om)+e*np.cos(om))
        ph = lambda tt: ((tt-a[2])/a[0]) % 1; w = 1/v.radial_velocity_error.values**2; g0 = ((v.radial_velocity.values-rv(tv))*w).sum()/w.sum(); p = np.linspace(0, 1, 400)
        D[ALIAS[n]] = dict(t=t.tolist(), oc=(y-X[:, :2]@c2).tolist(), s=s.tolist(), g=g.tolist(), h=(sg*amp*C.kepler(g, *a)[0]).tolist(), ph=ph(tv).tolist(), v=(v.radial_velocity.values-g0).tolist(), ev=v.radial_velocity_error.tolist(), p=p.tolist(), rv=rv(a[2]+p*a[0]).tolist())
    json.dump(dict(stars=out, loci=L, heavy=D), open(H+'figdata.json', 'w'), allow_nan=True); print(open(H+'../../paper/tab_heavy.tex').read()); print([(o['name'], round(o['A'], 3), o['group']) for o in out])
