"""False-alarm rate of the test: simulated data without any orbit, real epochs and orbits. usage: nullcal.py first last"""
from popfit import *
if __name__=='__main__':
    z=json.load(open(FIX)); fx=(z['f_w'],z['m_r'],z['s_r'],z['g']); R_=[b for b in ORB if not b.elig]; a,b_=map(int,sys.argv[1:3])
    with Pool(6) as Q:
        J=[(b,fx,simy(b,fx,False,1000+s),60) for s in range(a,b_) for b in R_]; R=np.array(Q.map(randstar,J,chunksize=12)).reshape(b_-a,len(R_),61).sum(1)
    p=(1+(R[:,1:]>=R[:,:1]).sum(1))/61; np.save(H+f'null_{a}.npy',np.c_[p,R[:,0]]); print('p<0.05:',(p<.05).mean(),'median',np.median(p),'Lambda no signal: median',np.median(R[:,0]).round(1),'max',R[:,0].max().round(1),'n',len(p))
