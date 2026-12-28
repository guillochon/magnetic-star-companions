"""Untimed magnetic stars with an accepted DR4 orbit: identifiers, orbits and TESS sector counts. No light curve is read. usage: sample.py <work folder>"""
import sys, subprocess, warnings, time, numpy as np, pandas as pd; warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor as T
from astroquery.mast import Catalogs, Observations as Ob
A = __file__.replace('\\', '/').rsplit('/', 2)[0]+'/'; W = sys.argv[1]+'/'; R = lambda f: pd.read_csv(A+f, dtype={'source_id': str, 'tic': str, 'TIC': str})
c, o, m = R('census/data/conf/case_sel.csv'), R('census/data/conf/orb.csv'), R('rematch/match.csv'); st = R('census/data/conf/stars.csv').set_index('TIC')
q = o[o.solution_type.isin(['AstroSpectroSB1', 'Orbital', 'SB1', 'SB2']) & o.period.between(15, 3500) & ~o.source_id.isin(m.source_id)]; c = c[c.source_id.isin(q.source_id)].drop_duplicates('source_id').copy()
c['Name'] = c.tic.map(st.Name); c['SpType'] = c.tic.map(st.SpType); c['src'] = c.tic.map(st.src)
open(W+'orb.adql', 'w').write('SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ('+','.join(c.source_id)+')'); subprocess.run([sys.executable, A+'census/atap.py', W+'orb.csv', '@'+W+'orb.adql'], check=True)
def tic(r):
    for k in range(4):
        try:
            t = Catalogs.query_region(f'{r.ra} {r.dec}', radius=6/3600, catalog='TIC').to_pandas(); t = t[(t.Tmag-r.phot_g_mean_mag).abs() < 1.2]; t = t[t.objType != 'EXTENDED'] if 'objType' in t else t
            return (None, None) if len(t) == 0 else tuple(t.assign(d=(t.Tmag-r.phot_g_mean_mag).abs()).sort_values('d')[['ID', 'Tmag']].iloc[0])
        except Exception: time.sleep(2)
    return None, None
with T(6) as ex: x = list(ex.map(tic, c.itertuples()))
c['TIC'] = [str(a) if a is not None else '' for a, _ in x]; c['Tmag'] = [b for _, b in x]; c = c[c.TIC != ''].drop_duplicates('TIC'); L = list(c.TIC)
def ls(k):
    for _ in range(4):
        try: return Ob.query_criteria(target_name=k, dataproduct_type='timeseries', obs_collection='HLSP', provenance_name=['TESS-SPOC', 'QLP'])['target_name', 'provenance_name', 'sequence_number'].to_pandas()
        except Exception: time.sleep(2)
    return pd.DataFrame(columns=['target_name', 'provenance_name', 'sequence_number'])
with T(3) as ex: s = pd.concat(list(ex.map(ls, [L[i:i+30] for i in range(0, len(L), 30)])))
s = s[(s.sequence_number < 200) & ~((s.provenance_name == 'QLP') & s.sequence_number.between(100, 199))]; c['nsec'] = c.TIC.map(s.groupby('target_name').sequence_number.nunique()).fillna(0).astype(int)
c[['TIC', 'Name', 'src', 'SpType', 'source_id', 'ra', 'dec', 'v', 'phot_g_mean_mag', 'Tmag', 'ruwe', 'nsec']].to_csv(W+'sample.csv', index=False)
print('with TIC', len(c), 'sectors:', np.percentile(c.nsec, [10, 25, 50, 75, 90]), '>=4:', (c.nsec >= 4).sum(), '>=6:', (c.nsec >= 6).sum(), '| overlap with old TIC', c.TIC.isin(R('inputs/stars.csv').TIC).sum())
