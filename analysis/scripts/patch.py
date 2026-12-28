"""Amendment 1 applied to v2/lc: idempotent (writes v2/lc2)."""
import os,glob,json,numpy as np
from astropy.io import fits
os.makedirs('v2/lc2',exist_ok=True)
f=glob.glob('tess/hlsp_tess-spoc*-s0077_*')[0]; d=fits.getdata(f,1); g=np.isfinite(d['TIME']); c=d['CADENCENO'][g].astype(float); j=(d['TIME']-d['TIMECORR'])[g]; t=d['TIME'][g]
c0,a,b,_=json.load(open('v2/cadence.json'))['77']; r=j-(a*(c-c0)+b)
n={'drop':0,'fix77':0}
for p in glob.glob('v2/lc/*.npz'):
    z=np.load(p); o={}
    for k in z.files:
        s=int(k[1:])
        if s>200 or (k[0]=='U' and s>=100): n['drop']+=1; continue
        v=z[k].copy()
        if k=='Q77': v[0]+=np.interp(v[0],t,r); n['fix77']+=1
        o[k]=v
    np.savez_compressed('v2/lc2/'+os.path.basename(p),**o)
print(n,'resid range s',r.min()*86400,r.max()*86400)
