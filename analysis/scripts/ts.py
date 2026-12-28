# time stamps: same cadence number, QLP vs TESS-SPOC (files already on disk)
import glob,re,numpy as np
from astropy.io import fits
from collections import defaultdict
g=defaultdict(dict)
for f in glob.glob('tess/*.fits'):
    b=f.replace('\\','/').split('/')[-1]
    m=re.search(r's(\d{4})-(\d{16})',b) if 'qlp' in b else re.search(r'(\d{16})-s(\d{4})',b)
    if not m or b.startswith('tess2'): continue
    k=(m[1],int(m[2])) if 'qlp' in b else (m[2],int(m[1])); g[k]['Q' if 'qlp' in b else 'S']=f
p=[(k,v) for k,v in g.items() if len(v)==2]; print('pairs',len(p)); by=defaultdict(list)
for k,v in p:
    with fits.open(v['Q']) as a, fits.open(v['S']) as b:
        q,s=a[1].data,b[1].data; ok=np.isfinite(s['TIME'])
        _,i,j=np.intersect1d(q['CADENCENO'],s['CADENCENO'][ok],return_indices=True)
        if len(i)<100: by[k[0]].append((np.nan,np.nan,len(i))); continue
        d=(q['TIME'][i]-s['TIME'][ok][j])*86400; by[k[0]].append((np.median(d),np.ptp(np.percentile(d,[1,99])),len(i)))
for s in sorted(by): x=np.array(by[s]); print(s,len(x),'median offset s %.2f  range %.2f..%.2f  within-sector drift %.2f'%(np.nanmedian(x[:,0]),np.nanmin(x[:,0]),np.nanmax(x[:,0]),np.nanmax(x[:,1])))
