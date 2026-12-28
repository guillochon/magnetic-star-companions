"""Late sectors: SPOC two-minute files or TESScut photometry, binned to 30 min. usage (work folder): ingest.py ; writes lc_late/<tic>.npz with keys S<sec> (SPOC) and C<sec> (cutout)"""
import sys, os, io, time, zipfile, threading, urllib.request, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor as T
from scipy.ndimage import label
from astropy.io import fits; from astropy.time import Time; from astropy.coordinates import get_body_barycentric; import astropy.units as u
from astroquery.mast import Observations as O
if os.name == 'nt': import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
H = os.path.dirname(os.path.abspath(__file__))+'/'; st = pd.concat([pd.read_csv(f, dtype=str) for f in (H+'../inputs/stars.csv', 'stars_new.csv')]).drop_duplicates('TIC').set_index('TIC')
W = {t: [int(x) for x in m.split() if 99 < int(x) < 1000] for f, c in (('sectors.csv', 'missing'), ('sectors_control.csv', 'late')) for t, m in pd.read_csv(H+f, dtype=str)[['tic', c]].fillna('').values}; W = {t: s for t, s in W.items() if s}
G = np.arange(4000, 4600, .25); EA = get_body_barycentric('earth', Time(G+2457000, format='jd', scale='tdb')).xyz.to(u.AU).value*499.004784/86400
def lt(t, ra, de): a, d = np.radians([ra, de]); return np.interp(t, G, np.array([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)])@EA)
def get(url):
    for k in range(5):
        try:
            b = urllib.request.urlopen(url, timeout=300).read()
            if b[:6] == b'SIMPLE' or b[:2] == b'PK': return b
        except Exception: pass
        time.sleep(3*(k+1))
def binn(t, *ys): k = np.floor(t*48).astype(int); _, i, c = np.unique(k, return_inverse=True, return_counts=True); return np.array([np.bincount(i, v)/c for v in (t, *ys)])
def times(d, ra, de): j = np.array(d['TIME'], float)-np.array(d['TIMECORR'], float); return j+lt(j, ra, de)
def spoc(url, ra, de):
    b = get('https://mast.stsci.edu/api/v0.1/Download/file?uri='+url)
    if b is None: return None
    d = fits.open(io.BytesIO(b))[1].data; y, s = (np.array(d[c], float) for c in ('PDCSAP_FLUX', 'SAP_FLUX')); t = times(d, ra, de); g = np.isfinite(t+y+s) & (d['QUALITY'] == 0) & (y > 0); return binn(t[g], y[g]/np.median(y[g])-1, s[g]/np.median(s[g])-1)
def cut(sec, ra, de):
    b = get(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={de}&y=7&x=7&units=px&sector={sec}')
    if b is None: return None
    z = zipfile.ZipFile(io.BytesIO(b)); d = fits.open(io.BytesIO(z.read(z.infolist()[0])))[1].data; F = np.array(d['FLUX'], float); t = times(d, ra, de); g = np.isfinite(t) & np.isfinite(F).all((1, 2)) & (d['QUALITY'] == 0) & (F.sum((1, 2)) > 0); F, t = F[g], t[g]
    if len(t) < 300: return None
    M = np.median(F, 0); e = np.ones((7, 7), bool); e[1:-1, 1:-1] = False; q = e & (M <= np.median(M[e])); bg = np.median(F[:, q], 1); M = np.median(F-bg[:, None, None], 0); c = M[2:5, 2:5]; pk = c.max(); L, _ = label(M > .2*pk); i, j = np.unravel_index(c.argmax(), (3, 3)); ap = L == L[i+2, j+2]
    y = (F-bg[:, None, None])[:, ap].sum(1); s = 1.4826*np.median(abs(bg-np.median(bg))); g = (bg < np.median(bg)+10*s) & (y > 0); return binn(t[g], y[g]/np.median(y[g])-1)
def main():
    os.makedirs('lc_late', exist_ok=True); tics = list(W); L = []
    for i in range(0, len(tics), 30):
        for k in range(5):
            try: r = O.query_criteria(target_name=tics[i:i+30], dataproduct_type='timeseries', obs_collection='TESS'); L.append(r['target_name', 'sequence_number', 'dataURL'].to_pandas()); break
            except Exception: time.sleep(4)
        else: sys.exit('MAST search failed')
    L = pd.concat(L); L = L[L.dataURL.astype(str).str.endswith('s_lc.fits')]; U = {(a, int(b)): c for a, b, c in L.values}; both = sorted((t, s) for t in W for s in W[t] if (t, s) in U)[::3][:12]
    J = [(t, s, 'S') for t in W for s in W[t] if (t, s) in U]+[(t, s, 'C') for t in W for s in W[t] if (t, s) not in U or (t, s) in both]; print(len(J), 'files', len(both), 'with both', flush=True)
    J = [j for j in J if not os.path.exists('lc_late/%s_%s%d.npy' % (j[0], j[2], j[1]))]
    def f(a):
        t, s, k = a; ra, de = float(st.ra[t]), float(st.dec[t])
        try: r = spoc(U[(t, s)], ra, de) if k == 'S' else cut(s, ra, de)
        except Exception as ex: return a, repr(ex)[:80]
        if r is None: return a, 'none'
        np.save(f'lc_late/{t}_{k}{s}.npy', r); return a, 'ok'
    with T(4) as ex: Z = list(ex.map(f, J))
    print(pd.Series([z[1] for z in Z]).value_counts().to_dict()); print([z for z in Z if z[1] != 'ok'])
if __name__ == '__main__': main()
