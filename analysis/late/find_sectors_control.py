import pandas as pd,time,warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Tesscut; from astropy.coordinates import SkyCoord; import astropy.units as u; from concurrent.futures import ThreadPoolExecutor as T
A=__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/'; st=pd.read_csv(A+'inputs/stars.csv',dtype=str).drop_duplicates('TIC').set_index('TIC'); c=pd.read_csv(A+'ctrl.csv',dtype={'tic':str}); print(c.columns.tolist(),len(c))
c=c[(c.err<100)&(c.dcq!=c.dcq+1)&(c.ruwe<1.2)&(~c.nss.astype(bool))]; ex=list(st[st.Name.isin(['HD 64369','HD 68476'])].index); l=ex+list(c.tic); print(ex,len(l))
def f(t):
    for k in range(6):
        try: return [int(x) for x in Tesscut.get_sectors(coordinates=SkyCoord(float(st.ra[t])*u.deg,float(st.dec[t])*u.deg))['sector']]
        except Exception as e: time.sleep(3)
with T(4) as ex_: Z=list(ex_.map(f,l))
r=[(t,st.Name[t],' '.join(map(str,sorted(s for s in z if 99<s<1000)))) for t,z in zip(l,Z) if z is not None]; print('failed',sum(z is None for z in Z)); r=pd.DataFrame(r,columns=['tic','Name','late']); r.to_csv('sec2.csv',index=False); r=r[r.late!='']; print(len(r),'with late sectors',r.late.str.split().map(len).sum()); print(r.to_string())
