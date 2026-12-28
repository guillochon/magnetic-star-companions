"""Gaia archive batch (async) query. usage: atap.py out.csv "ADQL" or @file [table.vot uploaded as tap_upload.t]"""
import sys,time,requests
U='https://gea.esac.esa.int/tap-server/tap/async'; out,q=sys.argv[1:3]; up=sys.argv[3] if len(sys.argv)>3 else None
if q.startswith('@'): q=open(q[1:]).read()
d=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',PHASE='RUN',QUERY=q); kw={}
if up: d['UPLOAD']='t,param:t'; kw['files']={'t':open(up,'rb').read()}
def go(f):
    for i in range(30):
        try:
            r=f()
            if r.status_code<500: return r
        except requests.RequestException: pass
        time.sleep(5)
    sys.exit(out+' server unavailable')
r=go(lambda:requests.post(U,data=d,timeout=60,**kw)); url=r.url
if '/async/' not in url: sys.exit(out+' submit failed '+r.text[:300])
t=time.time()
while True:
    p=go(lambda:requests.get(url+'/phase',timeout=30)).text.strip()
    if p in('COMPLETED','ERROR','ABORTED'): break
    time.sleep(5)
if p!='COMPLETED': sys.exit(f'{out} {p} '+go(lambda:requests.get(url+'/error',timeout=30)).text[:600])
r=go(lambda:requests.get(url+'/results/result',timeout=300)); open(out,'wb').write(r.content); print(out,r.content.count(b'\n'),'lines',round(time.time()-t),'s')
