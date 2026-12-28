"""Random assignments of the 18 orbits to the 18 stars of the first test, from ../swap.csv: 20 million instead of 20,000."""
import os, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__))+'/'; Z = pd.read_csv(H+'../swap.csv'); T = list(dict.fromkeys(Z.tic)); M = -2*np.log(Z.pivot(index='tic', columns='j', values='p').loc[T].values); n = len(T); f0 = np.trace(M); r = np.random.default_rng(3); c = tot = 0
for _ in range(100):
    s = M[np.arange(n), r.permuted(np.tile(np.arange(n), (200000, 1)), axis=1)].sum(1); c += int((s >= f0-1e-9).sum()); tot += len(s)
print(f'statistic {f0:.1f}; {c} of {tot} random assignments reach it: p = {(c+1)/(tot+1):.1e}')
