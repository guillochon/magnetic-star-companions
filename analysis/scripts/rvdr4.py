import sys;sys.path.insert(0,'v2')
from rv2 import *
def dr4(sid):
    d=pd.read_csv(f'v2/ep/{sid}_EPOCH_PARAMETERS_RVS_SINGLE'); g=d.rv_validity_flag.astype(str).str.lower().eq('true')&d.radial_velocity.notna(); d=d[g]; t=(d.obs_time_rv+0.)/86400e9 if d.obs_time_rv.abs().median()>1e10 else d.obs_time_rv.astype(float); return t.values+2455197.5-2457000,d.radial_velocity.values,d.radial_velocity_error.values
if __name__=='__main__':
    R=pd.read_csv('v2/final_table.csv',dtype={'source_id':str}).set_index('source_id'); out=[]
    for sid in list(R.index)+open('v2/pc.txt').read().split():
        ctl=sid not in R.index
        if not os.path.exists(f'v2/ep/{sid}_EPOCH_PARAMETERS_RVS_SINGLE'): continue
        t,v,ev=dr4(sid); row=S[S.gaia2==sid].iloc[0]
        if len(t)<9: print(row.Name,'few',len(t)); continue
        o=sborb(sid) if ctl else orbit(sid,float(row.Period)); s,es,Kp,rms,c,m=fitrv(t,v,ev,o,float(row.Period)); out.append(dict(Name=row.Name,ctl=ctl,n=len(t),t0=t.min(),t1=t.max(),ev=np.median(ev),rms=rms,Kp=Kp,k4=s,e4=es,k_mine=np.nan if ctl else R.kRV[sid],e_mine=np.nan if ctl else R.eRV[sid],k_time=np.nan if ctl else R.k[sid],sb2=os.path.getsize(f'v2/ep/{sid}_EPOCH_PARAMETERS_RVS_DOUBLE') if os.path.exists(f'v2/ep/{sid}_EPOCH_PARAMETERS_RVS_DOUBLE') else -1))
    D=pd.DataFrame(out); D.to_csv('v2/krv4.csv',index=False); print(D.round(2).to_string()); D=D[~D.ctl]; a=np.sign(D.k_time)*D.k4; w=1/(D.e4**2+.04); n=len(D)
    sg=((np.arange(2**n)[:,None]>>np.arange(n))&1)*2-1; print('n',n,'aligned',(a*w).sum()/w.sum(),1/np.sqrt(w.sum()),'sign flip p',((sg*(D.k4*w).values).sum(1)>=(a*w).sum()-1e-9).mean())
    for z in(2,3): g=abs(D.k4)/D.e4>z; print('>%d sigma'%z,g.sum(),'agree',(a[g]>0).sum(),list(D.Name[g&(a<0)]))
