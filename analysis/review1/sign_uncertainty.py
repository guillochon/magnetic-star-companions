"""Velocity test with uncertain signs of k from timing. The probability of a wrong sign is the larger of two
values: from a normal distribution with the k and error of the timing fit, and from the fits with orbits drawn from the DR4 errors (psign). usage: sign_uncertainty.py"""
import os, numpy as np, pandas as pd
from scipy.stats import norm
A = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '')
V = pd.read_csv(A+'krv4.csv').query('not ctl').set_index('Name'); T = pd.read_csv(A+'final_table.csv').set_index('Name').loc[V.index]
k, e = V.k4.values, V.e4.values; s = np.sign(V.k_time.values); assert (s == np.sign(T.k)).all(); w = 1/(e**2+.04); n = len(k); rng = np.random.default_rng(6)
q = np.maximum(norm.sf(abs(T.k.values)/T.ek.values), 1-T.psign.values); big = abs(k) > 2*e
print(pd.DataFrame(dict(k_time=T.k, e_time=T.ek, P_wrong=q, k_RV=k, e_RV=e, agree=s*k > 0)).sort_values('P_wrong', ascending=False).round(4).to_string())
null = np.sort(((((np.arange(2**n)[:, None] >> np.arange(n)) & 1)*2-1)*(k*w)).sum(1))
p = lambda x: (len(null)-np.searchsorted(null, x-1e-9))/len(null)
print('p with the best signs %.4f; expected number of wrong signs %.2f; P(no wrong sign) %.3f; P(none among the %d with k_RV > 2 sigma) %.3f' % (p((s*k*w).sum()), q.sum(), np.prod(1-q), big.sum(), np.prod(1-q[big])))
D = s*np.where(rng.random((200000, n)) < q, -1, 1); P = p((D*k*w).sum(1)); g = ((D*k > 0)[:, big]).sum(1)
print('drawn signs: p median %.4f, 95%% %.4f, 97.5%% %.4f, max %.4f; fraction with a smaller p than the best signs %.3f, larger %.3f, p > 0.05 %.5f' % (*np.percentile(P, [50, 95, 97.5]), P.max(), (P < p((s*k*w).sum())-1e-9).mean(), (P > p((s*k*w).sum())+1e-9).mean(), (P > .05).mean()))
print('number of the strong stars that agree:', {int(i): round(float((g == i).mean()), 4) for i in np.unique(g)})
x = s*(1-2*q); N2 = []; [N2.append(((((np.arange(a, a+2**14)[:, None] >> np.arange(n)) & 1)*2-1)*(k*w*abs(x))).sum(1)) for a in range(0, 2**n, 2**14)]
print('statistic weighted by the certainty of each sign: p = %.4f' % (np.concatenate(N2) >= (x*k*w).sum()-1e-9).mean())
for i in np.argsort(-q)[:3]:
    y = s.copy(); y[i] *= -1; print('sign of', V.index[i], 'reversed: p = %.4f' % p((y*k*w).sum()))
