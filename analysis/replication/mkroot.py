import sys; sys.path[:0]=['v2','.']
import os,shutil,pandas as pd,blind as B
os.makedirs('root/inputs',exist_ok=True); A=__file__.replace('\\','/').rsplit('/',2)[0]+'/'; [shutil.copy('v2/'+f,'root/inputs') for f in('stars.csv','orb.csv')]; shutil.rmtree('root/timing',ignore_errors=True); shutil.copytree('v2/toc','root/timing'); shutil.copy(A+'ctrl.csv','root')
from run import info
keep={f[:-4] for f in os.listdir('v2/lc2')}; c=pd.read_csv(A+'blind.csv',nrows=1).columns; r=[]
for t in keep:
    if not os.path.exists(f'v2/toc/{t}.csv'): continue
    i=info(t); P=float(B.S.loc[t].Period); o=B.orbit(B.S.loc[t].gaia2,P)
    if i and o: r.append(dict(tic=t,Name=B.S.loc[t].Name,n=i['n'],Prot=P,elig=i['elig'],**o))
pd.DataFrame(r).reindex(columns=c).to_csv('root/blind.csv',index=False); print(len(r),'stars in root')
