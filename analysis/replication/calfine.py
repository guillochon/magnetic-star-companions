"""The simulated sets of null_new_0.npy with the smallest p, repeated with 5000 random sets as for the real data. usage: AP_ROOT=<root> calfine.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cal import *
if __name__ == '__main__':
    p = np.load(os.path.dirname(os.path.abspath(__file__))+'/null_new_0.npy'); I = np.where(p <= .0051)[0]; z = json.load(open(FIX)); fx = (z['f_w'], z['m_r'], z['s_r'], z['g'])
    with Pool(3) as Q:
        for i in I: R = np.array(Q.map(randstar, [(b, fx, simy(b, fx, False, 20000+int(i)), 5000) for b in ORB], chunksize=2)).sum(0); print('set', i, 'Lambda', R[0].round(1), 'p', round((1+(R[1:] >= R[0]).sum())/5001, 4), flush=True)
