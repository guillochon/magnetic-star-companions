import sys,os,time,urllib.request,pandas as pd
from concurrent.futures import ThreadPoolExecutor as T
R=pd.read_csv('v2/blind.csv',dtype={'tic':str});S=pd.read_csv('v2/stars.csv',dtype=str).set_index('TIC')
ids=[S.loc[t].gaia2 for t in R[R.elig].tic]+['5290958052893757312','5519614823171180032']
ids=ids+open('v2/pc.txt').read().split(); J=[(i,r) for i in ids for r in('EPOCH_PARAMETERS_RVS_SINGLE','EPOCH_PARAMETERS_RVS_DOUBLE') if not os.path.exists(f'v2/ep/{i}_{r}')]; t0=time.time()
def g(a):
    i,r=a
    for k in range(4):
        if time.time()-t0>85: return 0
        try:
            b=urllib.request.urlopen(f'https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RETRIEVAL_TYPE={r}&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=csv',timeout=40).read()
            if b[:5]!=b'<html': open(f'v2/ep/{i}_{r}','wb').write(b); return 1
        except Exception as e: time.sleep(2)
    return 0
with T(5) as ex: d=list(ex.map(g,J))
print(len(J),'asked',sum(d),'got',round(time.time()-t0),'s')
