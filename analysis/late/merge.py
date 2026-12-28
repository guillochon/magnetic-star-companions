"""Work folders for timing.py: prod (one source per late sector) and both (the 12 sectors with two sources). Start period = earlier refined period."""
import os, glob, shutil, numpy as np, pandas as pd, sys
A = os.path.dirname(os.path.abspath(__file__)).replace('\\', '/')+'/../'; F = [os.path.basename(f)[:-4].split('_') for f in glob.glob('lc_late/*.npy')]; have = {}
for t, k in F: have.setdefault(t, []).append(k)
st = pd.concat([pd.read_csv(f, dtype=str) for f in (A+'inputs/stars.csv', 'stars_new.csv')]).drop_duplicates('TIC').set_index('TIC')
def toc(t):
    return next((f for f in (A+f'timing/{t}.csv', A+f'new9/timing/{t}.csv', A+f'replication/timing/{t}.csv') if os.path.exists(f)), None)
for t in have: st.loc[t, 'Period'] = repr(float(pd.read_csv(toc(t)).P[0]))
for w in ('prod', 'both'):
    os.makedirs(w+'/v2/lc2', exist_ok=True); shutil.copy(A+'scripts/clock.py', w); shutil.copy(A+'scripts/timing.py', w+'/v2'); st.reset_index().to_csv(w+'/v2/stars.csv', index=False)
    for t, ks in have.items():
        z = np.load(A+f'lightcurves/{t}.npz'); o = {k: z[k] for k in z.files}; two = {k[1:] for k in ks if k[0] == 'S'} & {k[1:] for k in ks if k[0] == 'C'}
        if w == 'both' and not two: continue
        for k in ks:
            if k[0] == 'C' and k[1:] in two and w == 'prod': continue
            o[('U' if k[0] == 'C' else 'S')+k[1:]] = np.load(f'lc_late/{t}_{k}.npy')
        np.savez_compressed(f'{w}/v2/lc2/{t}.npz', **o)
    print(w, len(os.listdir(w+'/v2/lc2')))
