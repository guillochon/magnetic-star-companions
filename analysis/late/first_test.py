"""The first test (blind.py) repeated with the late sectors, on all 166 stars. Run in a folder with v2/ ; after the prediction test."""
import sys; sys.path[:0] = ['v2', '.']
from blind import *
if __name__ == '__main__':
    A = __file__.replace('\\', '/').rsplit('/', 2)[0]+'/'; ids = pd.read_csv('../root/blind.csv', dtype=str).tic; o = pd.concat([pd.read_csv(A+f, dtype={'tic': str}) for f in ('blind.csv', 'replication/blind_new.csv')]).set_index('tic')
    with Pool(3) as q: R = pd.DataFrame([r for r in q.map(test, ids, chunksize=4) if r])
    R['k_old'] = R.tic.map(o.k); R['elig_old'] = R.tic.map(o.elig).astype(str); R.to_csv(A+'late/first_test.csv', index=False); e = R[R.elig.astype(bool)].sort_values('p'); print(e[['Name', 'type', 'Porb', 'n', 'med_err', 'pred', 'k_old', 'k', 'ek', 'chi1', 'p', 'elig_old']].round(3).to_string())
    print('eligible', len(e), 'Fisher p', fisher(e.p), '| newly eligible', (e.elig_old != 'True').sum(), 'p', fisher(e[e.elig_old != 'True'].p), '| median |k|', e.k.abs().median().round(2)); g = e[e.elig_old == 'True']; print('eligible before and still', len(g), 'same sign', (np.sign(g.k) == np.sign(g.k_old)).sum())
