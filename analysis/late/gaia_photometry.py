"""Timing precision of the Gaia DR4 G light curves: harmonic fit at the TESS period, split in two halves of the mission"""
import numpy as np,pandas as pd,glob,os
st=pd.read_csv('../rep/all/inputs/stars.csv',dtype=str).drop_duplicates('TIC').set_index('TIC'); b=pd.read_csv('../rep/all/blind.csv',dtype={'tic':str}).drop_duplicates('tic'); r=[]
for q in b.itertuples():
    f=f'ep/{st.gaia2[q.tic]}_EPOCH_PHOTOMETRY'
    if not os.path.exists(f): continue
    d=pd.read_csv(f); d=d[d.g_flux.gt(0)&d.g_obs_time.notna()]
    if len(d)<20: continue
    T=pd.read_csv(f'../rep/all/timing/{q.tic}.csv'); P=T.P[0]; t=d.g_obs_time.values+2455197.5-2457000; y=d.g_flux.values/np.median(d.g_flux)-1; g=abs(y-np.median(y))<6*1.4826*np.median(abs(y-np.median(y))); t,y=t[g],y[g]
    def fit(m):
        M=np.c_[np.ones(m.sum()),*[f(2*np.pi*j*(t[m]-2500)/P) for j in(1,2) for f in(np.cos,np.sin)]]; c=np.linalg.lstsq(M,y[m],rcond=None)[0]; s2=((y[m]-M@c)**2).sum()/(m.sum()-5); V=np.linalg.inv(M.T@M)*s2; k=1 if np.hypot(*c[1:3])**2>=4*np.hypot(*c[3:5])**2/1 else 2
        # combine both harmonics: error of a common shift
        D=np.array([-c[2],c[1],-2*c[4],2*c[3]])*2*np.pi/P; e=1/np.sqrt(D@np.linalg.inv(V[1:,1:])@D)*86400; return e,np.sqrt(s2),np.hypot(*c[1:3])
    e,s,a=fit(np.ones(len(t),bool)); r.append((q.Name,len(t),t.min(),t.max(),P,a*1e3,s*1e3,e,q.pred,str(q.elig)))
r=pd.DataFrame(r,columns='Name n t0 t1 P A_mmag rms_mmag e_all pred elig'.split()); r['per_third']=r.e_all*1.73; r['useful']=r.per_third<r.pred/2; print(len(r)); print(r[['n','A_mmag','rms_mmag','e_all','pred']].describe().round(1).to_string()); print('span',r.t0.min(),r.t1.max(),'useful (error per third of the mission below half the delay)',r.useful.sum()); print(r[r.useful].round(1).to_string())
