"""Simulated sets of null_0.npy with the smallest p, repeated with 5000 random orbits as for the real data. usage: AP_ROOT=<root> calfine.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test import *
if __name__ == '__main__':
    p = np.load(os.path.dirname(os.path.abspath(__file__))+'/null_0.npy'); N = [b for b in ORB if (lambda t: (t > T0).any() and (t < T0).sum() >= 3)(full(b.tic)[0])]; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    with Pool(6) as Q:
        for i in np.where(p <= .0051)[0]: R = np.array(Q.map(gain, [(b, fx, simy(b, fx, False, int(i)), 5000) for b in N], chunksize=1)).sum(0); print('set', i, 'gain', R[0].round(1), 'p', round((1+(R[1:] >= R[0]).sum())/5001, 4))
