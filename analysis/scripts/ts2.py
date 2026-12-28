import warnings;warnings.filterwarnings('ignore')
import glob,re,numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
import astropy.units as u
for S in ('0014','0080','0061','0040'):
    for f in glob.glob(f'tess/hlsp_tess-spoc*-s{S}_*'):
        tic=re.search(r'(\d{16})-s',f)[1]; q=glob.glob(f'tess/hlsp_qlp*s{S}-{tic}*')
        if not q: continue
        with fits.open(f) as b, fits.open(q[0]) as a:
            s=b[1].data; Q=a[1].data; ok=np.isfinite(s['TIME']); _,i,j=np.intersect1d(Q['CADENCENO'],s['CADENCENO'][ok],return_indices=True)
            t=s['TIME'][ok][j]; tc=s['TIMECORR'][ok][j]; ra,de=b[0].header['RA_OBJ'],b[0].header['DEC_OBJ']; n=SkyCoord(ra,de,unit='deg').cartesian.xyz.value
            jd=t-tc+2457000; E=get_body_barycentric('earth',Time(jd,format='jd',scale='tdb')).xyz.to(u.AU).value; lt=(n@E)*499.004784
            q_=Q['TIME'][i]
            k=[0,len(t)//2,-1]; print(S,tic,'SPOC TIMECORR s',np.round(tc[k]*86400,1),'astropy Earth light-time',np.round(lt[k],1),'| QLP-(JD) s',np.round((q_-(t-tc))[k]*86400,1),'| QLP-SPOC',np.round((q_-t)[k]*86400,1))
