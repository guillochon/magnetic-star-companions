"""What the test values look like when every star follows its orbit (simulated)."""
from popfit import *
if __name__=='__main__':
    z=json.load(open(FIX)); fx=(z['f_w'],z['m_r'],z['s_r'],z['g']); R_=[b for b in ORB if not b.elig]; n=18
    with Pool(6) as Q: R=np.array(Q.map(randstar,[(b,fx,simy(b,fx,True,3000+s),60) for s in range(n) for b in R_],chunksize=12)).reshape(n,len(R_),61).sum(1)
    print('signal in every star: own orbit',np.percentile(R[:,0],[5,50,95]).round(0),'random orbits (median of each set)',np.percentile(np.median(R[:,1:],1),[5,50,95]).round(0),'p max',((1+(R[:,1:]>=R[:,:1]).sum(1))/61).max().round(3))
