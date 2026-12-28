import warnings;warnings.filterwarnings('ignore')
import sys,re,time,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor as T
src=open('targets.py').read().split("fr=[]")[0]; exec(src)
fr=[]
for f,m in [('b20',{}),('net15',{'Star':'Name','Per':'Period','Vmagl':'Vmagmin','Vmagu':'Vmagmax'}),('hum16',{'Per':'Period','Vmax':'Vmagmin','Amp1':'A1'})]:
    x=rd(f'dat/{f}_cfa.tsv').rename(columns=m); x['src']=f; fr.append(x)
l=rd('dat/lb23_cfa.tsv').rename(columns={'LAMOST':'Name','Per':'Period','Gmag':'Vmagmin'}); l['A1']=pd.to_numeric(l.Amp,errors='coerce')/2000; l['src']='lb23'; l['TIC']=l.TIC; fr.append(l)
d=pd.concat(fr,ignore_index=True)
for c in ['Period','Vmagmin','Vmagmax','A1']: d[c]=pd.to_numeric(d[c],errors='coerce')
d['A']=d.A1.fillna((d.Vmagmax-d.Vmagmin)/2); c=SkyCoord(d.RAJ2000.values,d.DEJ2000.values,unit=('hourangle','deg')); d['ra']=c.ra.deg; d['dec']=c.dec.deg
d=d[(d.Period>=.4)&(d.Period<=8)&(d.A>=.005)].sort_values('Vmagmin').reset_index(drop=True)
old=pd.read_csv('dat/targets.csv',dtype=str).drop_duplicates('Name').set_index('Name')
def tic(i):
    r=d.iloc[i]
    if r.Name in old.index and isinstance(old.loc[r.Name].TIC,str): o=old.loc[r.Name]; return o.TIC,float(o.Tmag),str(o.gaia2).split('.')[0]
    for k in range(3):
        try:
            if r.src=='lb23': t=C.query_criteria(catalog='TIC',ID=str(r.TIC)).to_pandas()
            else:
                t=C.query_region(f'{r.ra} {r.dec}',radius=0.006,catalog='TIC').to_pandas(); t=t[t.Tmag<r.Vmagmin+1.2].sort_values('Tmag')
            return (str(t.ID.iloc[0]),t.Tmag.iloc[0],str(t.GAIA.iloc[0]).split('.')[0]) if len(t) else (None,)*3
        except Exception: time.sleep(1)
    return (None,)*3
t0=time.time()
with T(12) as ex: x=list(ex.map(tic,range(len(d))))
d[['TIC','Tmag','gaia2']]=x; d=d[d.TIC.notna()].drop_duplicates('TIC'); print('stars',len(d),d.src.value_counts().to_dict(),time.time()-t0)
d[['Name','src','ra','dec','Period','Vmagmin','A','TIC','Tmag','gaia2']].to_csv('v2/stars.csv',index=False)
