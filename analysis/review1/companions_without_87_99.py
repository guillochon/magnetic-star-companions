"""The decisions of ../companions without sectors 87-99, whose clock rests on QLP alone, and with a common offset of each of these sectors drawn from N(0, 40 s)."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'companions'))
import companions as c, numpy as np, pandas as pd
from multiprocessing import Pool
if os.name == 'nt': import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x4000)
def lim(tic):
    f = [c.H+f'../{x}/{tic}.csv' for x in ('late/timing', 'replication/timing', 'timing')]; d = pd.read_csv([x for x in f if os.path.exists(x)][0]); return d[(d.sec >= 87) & (d.sec <= 99)]
full = c.sectors
def job(x):
    d = lim(x.tic); m0 = c.verdict(c.solve(x), x); t, y, s = full(x.tic); bad = np.zeros(len(t), bool) if d.empty else np.array([np.abs(d.t.values-v).min() < 14 for v in t])
    if not bad.any(): return f'{x.Name:24s} no such sector | {m0}'
    if (~bad).sum() < 4: return f'{x.Name:24s} too few sectors left'
    c.sectors = lambda _: (t[~bad], y[~bad], s[~bad]); o = c.solve(x); c.sectors = lambda _: (t, y, np.where(bad, np.hypot(s, 40), s)); o2 = c.solve(x); c.sectors = full
    return f"{x.Name:24s} {bad.sum()} of {len(t)} dropped: |k| {o['k']:.2f} ({o['k16']:.2f}-{o['k84']:.2f}) p faint {o['faint star p']:.4f} bright {o['bright star p']:.4f} | all: {m0} | without: {c.verdict(o, x)} | 40 s added: bright p {o2['bright star p']:.4f} {c.verdict(o2, x)}"
if __name__ == '__main__':
    r = c.load(); e = r[(r.elig.astype(str) == 'True') & (r.chi1 <= 3)]
    with Pool(5) as Q:
        for l in Q.imap(job, [x for _, x in e.iterrows()]): print(l, flush=True)
