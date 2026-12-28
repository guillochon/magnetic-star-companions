"""Download TESS-SPOC (PDCSAP, SAP) and QLP (SAP) light curves in memory, correct times, bin to 30 min, keep only the bins.
usage: ingest.py list.txt   (one TIC per line). QLP time stamps are discarded and rebuilt from cadence numbers."""
import ctypes;ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import warnings;warnings.filterwarnings('ignore')
import sys,os,io,re,json,time,urllib.request,threading,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor as T
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
from astroquery.mast import Observations as O
S=pd.read_csv('v2/stars.csv',dtype=str).set_index('TIC')
tics=[x for x in open(sys.argv[1]).read().split() if not os.path.exists(f'v2/lc/{x}.npz')]; t0=time.time()
def ls(c):
    for k in range(4):
        try:
            r=O.query_criteria(target_name=c,dataproduct_type='timeseries',obs_collection='HLSP',provenance_name=['TESS-SPOC','QLP']); return r['target_name','provenance_name','sequence_number','dataURL'].to_pandas()
        except Exception as e: time.sleep(2)
    return pd.DataFrame(columns=['target_name','provenance_name','sequence_number','dataURL'])
with T(3) as ex: L=pd.concat(list(ex.map(ls,[tics[i:i+30] for i in range(0,len(tics),30)])))
L=L[L.dataURL.astype(str).str.endswith('lc.fits')].drop_duplicates(['target_name','provenance_name','sequence_number'])
G=np.arange(1300,4600,.25); EA=get_body_barycentric('earth',Time(G+2457000,format='jd',scale='tdb')).xyz.to(u.AU).value*499.004784/86400
def lt(t,ra,de):
    a,d=np.radians([ra,de]); n=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]); return np.interp(t,G,n@EA)
lk=threading.Lock(); CF='v2/cadence.json'; CAD=json.load(open(CF)) if os.path.exists(CF) else {}
def get(url):
    f='tess/'+url.split('/')[-1]
    if os.path.exists(f): return open(f,'rb').read()
    for k in range(3):
        try:
            b=urllib.request.urlopen('https://mast.stsci.edu/api/v0.1/Download/file?uri='+url,timeout=60).read()
            if b[:6]==b'SIMPLE': return b
        except Exception: time.sleep(2)
def binn(t,*ys):
    k=np.floor(t*48).astype(int); _,i,c=np.unique(k,return_inverse=True,return_counts=True); return [np.bincount(i,v)/c for v in (t,*ys)]
def star(tic):
    r=S.loc[tic]; ra,de=float(r.ra),float(r.dec); out={}; pend=[]
    for _,x in L[L.target_name==tic].iterrows():
        b=get(x.dataURL)
        if b is None: continue
        sec=int(x.sequence_number)
        with fits.open(io.BytesIO(b)) as h:
            d=h[1].data; c=np.array(d['CADENCENO'],float); t=np.array(d['TIME'],float); q=np.array(d['QUALITY'],int)
            if x.provenance_name=='TESS-SPOC':
                tc=np.array(d['TIMECORR'],float); g=np.isfinite(t)&np.isfinite(tc)
                if g.sum()>100:
                    p=np.polyfit(c[g]-c[g][0],(t-tc)[g],1); res=np.ptp((t-tc)[g]-np.polyval(p,c[g]-c[g][0]))*86400
                    with lk: CAD.setdefault(f'{sec}',[c[g][0],p[0],p[1],res])
                y=np.array(d['PDCSAP_FLUX'],float); s=np.array(d['SAP_FLUX'],float); g=np.isfinite(t)&np.isfinite(y)&np.isfinite(s)&(q==0)&(y>0)
                if g.sum()>100: a=binn(t[g],y[g]/np.median(y[g])-1,s[g]/np.median(s[g])-1); out[f'S{sec}']=np.array(a)
            else: pend.append((sec,c,t,np.array(d['SAP_FLUX'],float),q))
    for sec,c,t,y,q in pend:
        g=np.isfinite(t)&np.isfinite(y)&((q&~4096)==0)&(y>0)
        if g.sum()<=100: continue
        out[f'Q{sec}']=(c[g],t[g],y[g]/np.median(y[g])-1)
    return tic,ra,de,out
DT=[];LATE=[]
with T(8) as ex: R=list(ex.map(star,tics))
nf=0
for tic,ra,de,out in R:
    f={}
    for k,v in out.items():
        if k[0]=='S': f[k]=v.astype(np.float64); nf+=1; continue
        sec=k[1:]; c,t,y=v
        if sec in CAD:
            c0,a,b_,_=CAD[sec]; jd=a*(c-c0)+b_; tn=jd+lt(jd,ra,de); DT.append((tic,int(sec),np.median(t-tn)*86400)); f[k]=np.array(binn(tn,y)); nf+=1
        else:
            j=t-lt(t,ra,de); c0=np.floor(c[0]/1000)*1000; p=np.polyfit(c-c0,j,1); LATE.append((tic,int(sec),c0,p[0]*86400,p[1],np.ptp(j-np.polyval(p,c-c0))*86400)); f['U'+sec]=np.array(binn(t-1.94/86400,y)); nf+=1
    np.savez_compressed(f'v2/lc/{tic}.npz',**f)
json.dump(CAD,open(CF,'w')); pd.DataFrame(DT,columns=['tic','sec','qlp_minus_true_s']).to_csv('v2/dt.csv',mode='a',header=not os.path.exists('v2/dt.csv'),index=False)
pd.DataFrame(LATE,columns='tic sec c0 cad_s jd0 nonlin_s'.split()).to_csv('v2/late.csv',mode='a',header=not os.path.exists('v2/late.csv'),index=False)
print('stars',len(R),'light curves',nf,'sectors in table',len(CAD),'max cadence nonlinearity s',max(v[3] for v in CAD.values()),round(time.time()-t0,1),'s')
