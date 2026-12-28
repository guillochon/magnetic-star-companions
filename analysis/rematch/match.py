"""Match of the 1232 catalog stars to DR4 (the source within 5 arcsec that is closest in brightness), replacing the DR2 identifiers in inputs/stars.csv (column gaia2).
usage: match.py case.csv.gz [-v] (all DR4 sources within 5 arcsec, from census/cases.py). Writes match.csv: every star, its accepted DR4 source and how it compares with the old one."""
import sys, pandas as pd
A = __file__.replace('\\', '/').rsplit('/', 2)[0] + '/'
s = pd.read_csv(A+'inputs/stars.csv', dtype={'TIC': str, 'gaia2': str}); old = set(pd.read_csv(A+'inputs/src.csv', dtype={'source_id': str}).source_id)
c = pd.read_csv(sys.argv[1], dtype={'tic': str, 'source_id': str}); c['dm'] = c.phot_g_mean_mag-c.v
n5 = c.tic.nunique(); g = c.assign(a=lambda d: d.dm.abs()).sort_values('a').drop_duplicates('tic'); dup = g[g.duplicated('source_id', keep=False)]
m = s[['TIC', 'Name', 'Vmagmin', 'gaia2']].rename(columns={'gaia2': 'dr2_id'}).merge(g[['tic', 'source_id', 'sep', 'phot_g_mean_mag', 'ruwe', 'astrometric_params']], left_on='TIC', right_on='tic', how='left').drop(columns='tic')
m['old_in_dr4'] = m.dr2_id.isin(old)
m['status'] = ['unmatched' if pd.isna(x) else 'new' if not o else 'same' if x == d else 'changed' for x, o, d in zip(m.source_id, m.old_in_dr4, m.dr2_id)]
m.to_csv(A+'rematch/match.csv', index=False)
print('catalog', len(s), '| source within 5 arcsec', n5, '| accepted', m.source_id.notna().sum(), '| distinct', m.source_id.nunique(), '| old', m.old_in_dr4.sum()); print(m.status.value_counts().to_dict(), 'of the unmatched, old id in DR4:', (m.status.eq('unmatched') & m.old_in_dr4).sum())
if len(dup): print('one source for two stars:\n', dup[['tic', 'source_id', 'sep', 'dm']].to_string())
if '-v' in sys.argv: print(m[m.status.eq('unmatched')].merge(c[['tic', 'source_id', 'sep', 'phot_g_mean_mag', 'dm']], left_on='TIC', right_on='tic', how='left', suffixes=('', '_c'))[['Name', 'Vmagmin', 'dr2_id', 'old_in_dr4', 'source_id_c', 'sep_c', 'phot_g_mean_mag_c']].to_string()); print(m[m.status.eq('changed')][['Name', 'Vmagmin', 'phot_g_mean_mag', 'sep', 'dr2_id', 'source_id']].to_string())
