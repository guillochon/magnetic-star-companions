"""usage: run.py power | test | test2 | tables <file> | fit <file> <first> <last> | sims <first> <last>"""
from popfit import *
from scipy.special import ndtr
def fitjob(a): return mcmc(*a)
if __name__=='__main__':
    cmd=sys.argv[1]; T0=time.time()
    with Pool(6) as Q:
        REST=[b for b in ORB if not b.elig]
        if cmd=='controls': sys.exit('controls.json was made with the first model (commit 0a968d5); it is kept fixed because the test used it')
        if cmd in('power','test'):
            z=json.load(open(FIX)); fx=(z['f_w'],z['m_r'],z['s_r'],z['g'])
            if cmd=='power':
                on=[]; 
                for s in range(24):
                    R=np.array(Q.map(randstar,[(b,fx,simy(b,fx,s<16,s),150) for b in REST])).sum(0); on.append((1+(R[1:]>=R[0]).sum())/151)
                print('power (signal present, p<0.05):',np.mean(np.array(on[:16])<.05),np.round(sorted(on[:16]),3)); print('no signal: p',np.round(sorted(on[16:]),2))
            else:
                R=np.array(Q.map(randstar,[(b,fx,None,2000) for b in REST],chunksize=2)); s=R.sum(0); p=(1+(s[1:]>=s[0]).sum())/2001; print(f'TEST of {len(REST)} unused stars: Lambda {s[0]:.2f}, random orbits median {np.median(s[1:]):.2f}, 95% {np.percentile(s[1:],95):.2f}, p={p:.4f} ->','PASSED' if p<.05 else 'NOT PASSED')
                d=pd.DataFrame(dict(Name=[b.Name for b in REST],n=[b.n for b in REST],type=[b.type for b in REST],pred=[b.pred for b in REST],lam=R[:,0])); d.to_csv(H+'unused_stars.csv',index=False); print(d.sort_values('lam').round(2).iloc[[*range(6),*range(-8,0)]].to_string())
        if cmd=='tables':
            C=stack(Q.map(ctab,[(c,False) for c in CT])); Cw=stack(Q.map(ctab,[(c,True) for c in CT])); z=stack(Q.map(otab,[(b,'',False) for b in ORB],chunksize=2)); zw=stack(Q.map(otab,[(b,'',True) for b in ORB],chunksize=2))
            r=np.random.default_rng(5); sw=[]
            for q in range(3): j=r.permutation(len(ORB)); sw.append(stack(Q.map(swaptab,[(ORB[i],ORB[j[i]]) for i in range(len(ORB)) if i!=j[i]],chunksize=2)))
            nm=np.array([b.Name for b in ORB]); el=np.array([bool(b.elig) for b in ORB]); m=lambda k:tuple(x[k] for x in z); N3=(None,)*3; N2=(None,)*2
            V={'all':(*z,*C),'without HD 63204, HD 210071':(*m(~np.isin(nm,['HD 63204','HD 210071'])),*C),'without the 18 stars':(*m(~el),*C),'only the 18 stars':(*m(el),*C),'without controls':(*z,*N2),'white-noise wander':(*zw,*Cw),**{f'swapped orbits {i+1}':(*s,*C) for i,s in enumerate(sw)}}
            import pickle; pickle.dump(V,open(sys.argv[2],'wb'))
        if cmd=='fit':  # run.py fit <tables> <first> <last>
            import pickle; V=pickle.load(open(sys.argv[2],'rb')); ks=list(V)[int(sys.argv[3]):int(sys.argv[4])]; out=Q.map(fitjob,[(V[k],sd) for k in ks for sd in(0,1)],chunksize=1)
            for i,k in enumerate(ks):
                a,b=out[2*i],out[2*i+1]; q=summ(np.concatenate([a,b])); c=np.concatenate([a,b]); near=(1-c[:,8])*c[:,0]*(ndtr((1.5-c[:,1])/c[:,2])-ndtr((.5-c[:,1])/c[:,2])); q['f_near']=[round(float(v),3) for v in np.percentile(near,[50,2.5,16,84,97.5])]; q['chains_differ_sd']=round(float(np.max(np.abs(a.mean(0)-b.mean(0))/a.std(0))),2); json.dump(q,open(H+'fit_'+k.replace(' ','_').replace(',','')+'.json','w')); print(f'{k:30s}',' '.join(f"{n}={q[n][0]:.2f} [{q[n][1]:.2f},{q[n][4]:.2f}]" for n in [*NM,'f_near']),'d',q['chains_differ_sd'],flush=True)
                if k=='all': np.save(H+'chain_all.npy',np.concatenate([a,b]).astype('f4')[::11])
        if cmd=='sims':  # run.py sims <first> <last>
            r=np.random.default_rng(77); a,b_=int(sys.argv[2]),int(sys.argv[3]); TH=[(r.uniform(.4,1),r.uniform(.7,1.3),r.uniform(.05,.4),.3,2.2,.6,.55,.3,.03) for _ in range(b_)][a:b_]; J=[]
            for i,th in enumerate(TH): J.append((*stack(Q.map(simstar,[(b,th,500+a+i) for b in ORB],chunksize=2)),*stack(Q.map(simstar,[(c,th,500+a+i) for c in CT],chunksize=4))))
            out=Q.map(fitjob,[(j,0,30,1100,450) for j in J],chunksize=1); rows=[[*(np.mean(c[:,i]<th[i]) for i in range(3)),*th[:3],*np.median(c[:,:3],0)] for c,th in zip(out,TH)]; np.save(H+f'sims_{a}.npy',np.array(rows)); print(np.round(rows,2))
        if cmd=='test2':
            z=json.load(open(FIX)); fx=(z['f_w'],z['m_r'],z['s_r'],z['g']); bad=['HD 201834','J203252.92+440742.5','J042410.70+540958.6']; K=[b for b in REST if b.Name not in bad]
            R=np.array(Q.map(randstar,[(b,fx,None,1000) for b in K],chunksize=2)); o=np.argsort(R[:,1:].mean(1)-R[:,0]); s=R.sum(0); print('without the 3 lost stars',len(K),'Lambda',s[0].round(1),'random',np.median(s[1:]).round(1),'p',(1+(s[1:]>=s[0]).sum())/1001)
            s=R[o[5:]].sum(0); print('and without the 5 stars that favor the orbits most:',s[0].round(1),np.median(s[1:]).round(1),'p',(1+(s[1:]>=s[0]).sum())/1001); print([K[i].Name for i in o[:5]])
        print(round(time.time()-T0),'s')
