"""Data folders that include the nine stars. usage: build.py work <folder>  (inputs for ingest/patch/timing) | root <folder> <folder with new timing>  (inputs for popfit, set AP_ROOT to it)"""
import sys, os, shutil, pandas as pd
A = __file__.replace('\\', '/').rsplit('/', 2)[0] + '/'; mode, W = sys.argv[1], sys.argv[2].rstrip('/') + '/'; R = lambda f: pd.read_csv(A+f, dtype=str)
NINE = ['HD 152099', 'J223811.04+533238.4', 'J052621.99+491939.9', 'J051540.30+370025.0', 'HD 58151', 'J004555.55+553553.8', 'HD 136575', 'J034550.78+592754.7', 'J081342.91-053547.1']; CHECK = ['HD 248784', 'HD 213871']
s, m, o, n = R('inputs/stars.csv'), R('rematch/match.csv').set_index('Name'), R('inputs/orb.csv'), R('rematch/orb.csv')
k = s.Name.isin(NINE); assert k.sum() == 9; s.loc[k, 'gaia2'] = s.Name[k].map(m.source_id); o = pd.concat([o, n[n.source_id.isin(s.gaia2[k])]])
D = W+('v2/' if mode == 'work' else 'inputs/'); os.makedirs(D, exist_ok=True)
for f in os.listdir(A+'inputs'): shutil.copy(A+'inputs/'+f, D)
s.to_csv(D+'stars.csv', index=False); o.to_csv(D+'orb.csv', index=False); s[k].TIC.to_csv(W+'nine.txt', index=False, header=False)
if mode == 'work':
    for f in os.listdir(A+'scripts'): shutil.copy(A+'scripts/'+f, D)
    shutil.copy(A+'scripts/clock.py', W); [os.makedirs(W+d, exist_ok=True) for d in ('v2/lc', 'tess')]; s[s.Name.isin(NINE+CHECK)].TIC.to_csv(W+'list.txt', index=False, header=False)
else:
    shutil.copytree(A+'timing', W+'timing', dirs_exist_ok=True); [shutil.copy(sys.argv[3]+'/'+f, W+'timing') for f in os.listdir(sys.argv[3]) if f.endswith('.csv')]; shutil.copy(A+'ctrl.csv', W)
    b = R('blind.csv'); e = R('new9/blind9.csv'); pd.concat([b, e[b.columns]]).to_csv(W+'blind.csv', index=False)
print(mode, W, 'orbit rows', len(o))
