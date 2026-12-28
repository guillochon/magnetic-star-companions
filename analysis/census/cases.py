"""Match the Ap/Bp catalog stars to DR4 within 5 arcsec through the sky cell in source_id. usage: cases.py <stars.csv> <out folder>"""
import sys,subprocess,numpy as np,pandas as pd,astropy.units as u
from astropy_healpix import HEALPix
from astropy.coordinates import SkyCoord
st=pd.read_csv(sys.argv[1]); W=sys.argv[2]+'/'; H=HEALPix(nside=2**12,order='nested'); R=5/3600
cells=set()
for r in st.itertuples(): cells|=set(H.cone_search_lonlat(r.ra*u.deg,r.dec*u.deg,R*u.deg).tolist())
cells=sorted(cells); C='source_id,ra,dec,ecl_lat,b,phot_g_mean_mag,bp_rp,parallax,parallax_error,astrometric_params,vbroad,rv_nb_transits,grvs_mag,ruwe'
ps=[]
NK=max(4,len(cells)//450)
for k in range(NK):
    w=' OR '.join(f'source_id BETWEEN {c<<35} AND {((c+1)<<35)-1}' for c in cells[k::NK])
    open(W+f'c{k}.adql','w').write(f'SELECT {C} FROM gaiadr4.gaia_source WHERE ({w}) AND phot_g_mean_mag<16.5')
    if len([p for p in ps if p.poll() is None])>=5: ps[-5].wait()
    ps.append(subprocess.Popen([sys.executable,__file__.replace('cases.py','atap.py'),W+f'c{k}.csv','@'+W+f'c{k}.adql']))
if any(p.wait() for p in ps): sys.exit('query failed')
g=pd.concat([pd.read_csv(W+f'c{k}.csv') for k in range(NK)]); a=SkyCoord(st.ra.values*u.deg,st.dec.values*u.deg); b=SkyCoord(g.ra.values*u.deg,g.dec.values*u.deg)
i,j,s,_=b.search_around_sky(a,5*u.arcsec)
o=pd.concat([st.iloc[i][['TIC','ra','dec','Vmagmin']].set_axis(['tic','ra0','dec0','v'],axis=1).reset_index(drop=True),g.iloc[j].reset_index(drop=True)],axis=1); o['sep']=s.arcsec
o.to_csv(W+'case.csv',index=False); print(len(cells),'cells',len(g),'sources',o.tic.nunique(),'of',len(st),'stars with a source within 5 arcsec')
