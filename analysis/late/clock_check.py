"""Spacecraft time in the cutouts against the UTC start time in the name of each full-frame image. usage: clock_check.py <sector> ..."""
import sys, io, zipfile, urllib.request, re, numpy as np, pandas as pd; from astropy.io import fits; from astropy.time import Time
from concurrent.futures import ThreadPoolExecutor as T
m = pd.read_csv('sec.csv', dtype=str); st = pd.read_csv('../rep/all/inputs/stars.csv', dtype=str).drop_duplicates('TIC').set_index('TIC')
def f(sec):
    try:
        t = [a for a, b in zip(m.tic, m.missing.fillna('')) if sec in b.split()][0]; b = urllib.request.urlopen(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={st.ra[t]}&dec={st.dec[t]}&y=1&x=1&units=px&sector={sec}', timeout=200).read(); z = zipfile.ZipFile(io.BytesIO(b)); d = fits.open(io.BytesIO(z.read(z.infolist()[0])))[1].data[::200]
        n = [re.search(r'tess(\d{4})(\d{3})(\d\d)(\d\d)(\d\d)', str(x)).groups() for x in d['FFI_FILE']]; u = Time([f'{a}:{b}:{c}:{e}:{g}' for a, b, c, e, g in n], scale='utc').tdb.jd-2457000; r = ((d['TIME']-d['TIMECORR'])-u)*86400-100; return sec, len(r), np.median(r).round(2), np.ptp(r).round(2)
    except Exception as e: return sec, repr(e)[:80]
with T(4) as ex: [print(*x) for x in ex.map(f, sys.argv[1:])]
