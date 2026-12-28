import sys,json;sys.path.insert(0,'v2')
from blind import *
F=pd.read_csv('v2/final_table.csv',dtype={'tic':str,'source_id':str}); o_={}
for _,r in F.iterrows():
    t,y,e,P,sec=sectors(r.tic); o=orbit(r.source_id,P); T=np.linspace(t.min()-60,t.max()+60,600); w=1/e; A=np.c_[np.ones_like(t),t/1000-2.5]; h=o['pred']*kep(t,o['Porb'],o['ecc'],o['tp'],o['om'])[0]; H=np.c_[A,h]; c=np.linalg.lstsq(H*w[:,None],y*w,rcond=None)[0]; z=o['pred']*kep(T,o['Porb'],o['ecc'],o['tp'],o['om'])[0]
    o_[r.Name]=dict(t=list(t),oc=list(y-A@c[:2]),e=list(e),T=list(T),m1=list(np.sign(c[2])*z),k=c[2],Porb=o['Porb'])
json.dump(o_,open('v2/figdata.json','w'))
