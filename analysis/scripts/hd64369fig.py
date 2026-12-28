import sys,json;sys.path.insert(0,'v2')
from jfit import *
D=setup('HD 64369',.312); J=[z for z in json.load(open('v2/jfit.json')) if z[0]=='HD 64369' and z[1]==-1. and z[2]==1.][0]; p=np.array(J[6]); T=np.linspace(-150,4100,500)
D2=dict(D); D2['tt']=T; D2['et']=np.ones(len(T)); D2['oc']=np.zeros(len(T)); full=model(D2,p,.02,-1.,True)[3]; m=model(D,p,.02,-1.,True)[3]; w=1/D['et']; H=np.c_[np.ones(len(m)),D['tt']/1000-2.5]; c=np.linalg.lstsq(H*w[:,None],(D['oc']-m)*w,rcond=None)[0]
P=np.exp(p[0]); ec=.95/(1+np.exp(-p[1])); X,Y=ell(D['t'],P,ec,p[2]*P); orb=(p[3]*X+p[5]*Y)*D['c']+(p[4]*X+p[6]*Y)*D['s']; wa=1/np.hypot(D['e'],.02); co=np.linalg.lstsq(D['L']*wa[:,None],(D['y']-orb)*wa,rcond=None)[0]; r=D['y']-orb-D['L']@co; c5=np.linalg.lstsq(D['L']*wa[:,None],D['y']*wa,rcond=None)[0]; r5=D['y']-D['L']@c5
json.dump(dict(T=list(T),full=list(full+c[0]+c[1]*(T/1000-2.5)),tt=list(D['tt']),oc=list(D['oc']),et=list(D['et']),t=list(D['t']),r=list(r),r5=list(r5),ea=list(1/wa),lin=list(c)),open('v2/hd64369.json','w')); print('rms5',np.std(r5),'rms orb',np.std(r))
