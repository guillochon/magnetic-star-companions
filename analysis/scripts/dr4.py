import pandas as pd,subprocess,io
d=pd.read_csv('v2/stars.csv',dtype=str); ids=[x for x in d.gaia2.dropna() if x.isdigit()]
print(len(d),len(ids))
def run(jobs):
    ps=[subprocess.Popen(['bash','tap.sh',f,q],stdout=subprocess.PIPE) for f,q in jobs]
    for p in ps: print(p.communicate()[0].decode().strip())
ch=[ids[i:i+450] for i in range(0,len(ids),450)]
J=[]
for n,c in enumerate(ch):
    L=','.join(c)
    J+=[(f'v2/src{n}.csv',f"SELECT source_id,ra,dec,phot_g_mean_mag,ruwe,parallax,parallax_error,radial_velocity,radial_velocity_error,rv_nb_transits,vbroad FROM gaiadr4.gaia_source WHERE source_id IN ({L})"),
        (f'v2/orb{n}.csv',f"SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({L})"),(f'v2/acc{n}.csv',f"SELECT * FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({L})")]
import os
bad=lambda f: not os.path.exists(f) or not open(f,encoding='utf8',errors='replace').read(200).startswith(('source_id','solution_id','correlations')) and 'html' in open(f,encoding='utf8',errors='replace').read(300)
J=[j for j in J if bad(j[0])]; print('refetch',[j[0] for j in J]); run(J)
for k in ('src','orb','acc'):
    x=pd.concat([pd.read_csv(f'v2/{k}{n}.csv',dtype={'source_id':str,'solution_id':str}) for n in range(len(ch))]); x.to_csv(f'v2/{k}.csv',index=False); print(k,len(x),x.source_id.nunique())
o=pd.read_csv('v2/orb.csv',dtype={'source_id':str}); print(o.solution_type.value_counts())
s=pd.read_csv('v2/src.csv',dtype={'source_id':str}); m=d.merge(s,left_on='gaia2',right_on='source_id'); import numpy as np
sep=np.hypot((m.ra_x.astype(float)-m.ra_y)*np.cos(np.radians(m.dec_y)),m.dec_x.astype(float)-m.dec_y)*3600; dm=m.phot_g_mean_mag-m.Vmagmin.astype(float); print('matched',len(m),'bad sep>5"',(sep>5).sum(),'|dG|>0.7',(abs(dm)>.7).sum())
