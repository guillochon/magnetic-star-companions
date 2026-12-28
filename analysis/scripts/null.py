import sys;sys.path.insert(0,'v2')
import json,joint
from joint import *
J=json.load(open('v2/joint.json')); nm='HD 64369'; D0=list(data(nm)); f=np.sqrt(J[nm+'t'][0]/(len(D0[0])-7)); D0[2]=D0[2]*f; x0=np.array(J[nm+'t'][1])
def draw(s):
    D=list(D0); 
    if s>=0:
        rng=np.random.default_rng(s); x=x0.copy(); x[2]=rng.uniform(0,2*np.pi); 
        m=lambda x:AU*xyz(D[0],np.exp(x[0]),.95/(1+np.exp(-x[1])),x[2],np.exp(x[3]),x[4],np.tanh(x[5]),x[6])[2]
        D[1]=m(x)+(D0[1]-m(x0))[rng.permutation(len(D0[0]))]
    a=fit(D,'t',6,s+9)[0]; c,x=fit(D,'tg',10,s+9); return s,a,c,np.exp(x[0]),np.exp(x[3])
if __name__=='__main__':
    with Pool(6) as q: R=np.array(q.map(draw,[-1,-2,-3]+list(range(48)),chunksize=1))
    print('error scale',f.round(3)); o=R[R[:,0]<0]; print('real: t-only, joint',o[:,1].min().round(1),o[:,2].min().round(1),'P',o[o[:,2].argmin(),3].round()); n=R[R[:,0]>=0]; d=n[:,2]-n[:,1]
    print('null joint-minus-timing chi2 quantiles',np.percentile(d,[5,10,25,50,75]).round(1),'real',(o[:,2].min()-o[:,1].min()).round(1),'fraction as good',(d<=o[:,2].min()-o[:,1].min()).mean())
