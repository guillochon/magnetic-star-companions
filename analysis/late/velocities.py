import sys; sys.path[:0]=['v2','.']
import warnings; warnings.filterwarnings('ignore')
from rvdr4 import *
if __name__=='__main__':
    for sid,P,kt in(('5847573857295847040',1.27230,2.255),('2035017940833681792',.86060,2.028)):
        o=orbit(sid,P); t,v,e=dr4(sid); print('\n',sid,'P_orb %.0f'%o['Porb'],'ecc %.2f'%o['ecc'],'DR4 velocities',len(t),'span',np.ptp(t).round(),'median error',np.median(e).round(2),'sd',v.std().round(2))
        s,es,K,rms,c,m=fitrv(t,v,e,o,P); print('DR4 velocities: k_RV %.2f +- %.2f, predicted half-range %.2f km/s for k=1, scatter %.2f'%(s,es,K,rms))
        for w in((847.2,868.8),(847.2,857.5),(857.5,868.8)):
            t2,v2,e2=rvl(sid,w); s,es,K,rms,c,m=fitrv(t2,v2,e2,o,P); print('own velocities',w,len(t2),'k_RV %.2f +- %.2f scatter %.2f'%(s,es,rms))
