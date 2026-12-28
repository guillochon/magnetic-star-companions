"""sectors in which TESS observed each star (TESScut) against those already timed"""
import pandas as pd,time,warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Tesscut; from astropy.coordinates import SkyCoord; import astropy.units as u; from concurrent.futures import ThreadPoolExecutor as T
st=pd.read_csv('../rep/all/inputs/stars.csv',dtype=str).drop_duplicates('TIC').set_index('TIC'); b=pd.read_csv('../rep/all/blind.csv',dtype={'tic':str})
def f(t):
    for k in range(3):
        try: return sorted(int(x) for x in Tesscut.get_sectors(coordinates=SkyCoord(float(st.ra[t])*u.deg,float(st.dec[t])*u.deg))['sector'])
        except Exception as e: time.sleep(3)
    return None
with T(4) as ex: Z=list(ex.map(f,b.tic))
r=[]
for t,z in zip(b.tic,Z):
    d=pd.read_csv(f'../rep/all/timing/{t}.csv'); h=set(d.sec); r.append((t,b.Name[b.tic==t].iloc[0],len(h),None if z is None else len(z),' '.join(map(str,sorted(set(z or [])-h)))))
r=pd.DataFrame(r,columns=['tic','Name','timed','observed','missing']); r.to_csv('sec.csv',index=False); print('failed',r.observed.isna().sum()); m=pd.Series(' '.join(r.missing).split()).astype(int); print('timed',r.timed.sum(),'observed',r.observed.sum(),'missing',len(m)); print(m.value_counts().sort_index().to_dict())
