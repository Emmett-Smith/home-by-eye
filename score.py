"""Scores the frozen method once against NASA's path. Writes data/score.json."""
import pickle, json, numpy as np
from scipy.integrate import solve_ivp
from filter import *; import truth
def fine(x,t0,t1,events=None):
    def f(t,y):
        r=y[:3]; m=sky.moon(t); s=sky.sun(t); n=np.linalg.norm; a=-G['earth']*r/n(r)**3; k=1.5*J2*G['earth']*6378.137**2/n(r)**5; z=5*r[2]**2/(r@r); a=a-k*r*np.array([1-z,1-z,3-z])
        for g,b in ((G['moon'],m),(G['sun'],s)): a=a-g*((r-b)/n(r-b)**3+b/n(b)**3)
        return np.r_[y[3:],a]
    return solve_ivp(f,(t0,t1),x,method='DOP853',rtol=1e-10,atol=1e-6,dense_output=True,events=events)
def lowest(sol,b,t0,t1):
    from scipy.optimize import minimize_scalar
    g=np.linspace(t0,t1,4000); d=np.linalg.norm(sol(g).T[:,:3]-sky.body(b,g),axis=1); k=d.argmin(); r=minimize_scalar(lambda t:np.linalg.norm(sol(t)[:3]-sky.body(b,t)),bounds=(g[max(k-1,0)],g[min(k+1,len(g)-1)]),method='bounded',options=dict(xatol=1e-3)); return r.x,r.fun
if __name__=='__main__':
    H=pickle.load(open('scratch/hist.pkl','rb')); S=truth.load(True); T=lambda t:truth.at(t,S); out=dict(filter=[],photos=[]); u=lambda v:v/np.linalg.norm(v)
    def rec(p,t,kind,k):
        X,V=p.at([t]); e=X[0,:3]-T(t); w=u(T(t)-sky.body(p.S[-1][0]['b'],t)); m=float(e@np.linalg.solve(V[0],e)); r=dict(session=k,kind=kind,t=t,miss=float(np.linalg.norm(e)),along=float(e@w),side=float(np.linalg.norm(e-(e@w)*w)),sigma=float(np.sqrt(np.trace(V[0]))),inside=m<7.815,maha2=m); out['filter'].append(r); print(f"{k} {kind:9s} miss {r['miss']:8.0f} km  along {r['along']:7.0f} side {r['side']:7.0f}  expected {r['sigma']:7.0f}  inside {r['inside']} ({m:.1f})")
    ends=[p.S[-1][-1]['t'] for p in H]; st=[p.S[-1][0]['t'] for p in H]
    for k,p in enumerate(H):
        rec(p,ends[k],'session',k)
        if k+1<len(H): rec(p,(ends[k]+st[k+1])/2,'mid-gap',k); rec(p,st[k+1],'arrival',k)
        X0,_=H[0].at([ends[k]]); print('    coasting from April 3:',round(float(np.linalg.norm(X0[0,:3]-T(ends[k])))),'km'); out['filter'][-1]['x']=0; out.setdefault('coast',[]).append(float(np.linalg.norm(X0[0,:3]-T(ends[k]))))
    print('single photos')
    for k,p in enumerate(H):
        w=lambda t:p.at([t],False)[0,:3]; I=[m['i'] for m in p.S[-1]]; b=p.S[-1][0]['b']; al=[]
        for m in p.S[-1]:
            X=T(m['t'])-sky.body(b,m['t']); d=np.linalg.norm(X); q=dict(i=m['i'],session=k,b=b,true=float(d),err=float(m['d']-d),naive=float(np.nan)); al.append(q['err'])
            if m['star']: e=m['X']-X; q['miss']=float(np.linalg.norm(e)); q['side']=float(np.linalg.norm(e-(e@X)*X/d**2))
            out['photos'].append(q)
        print(k,b,'distance',round(d),'range error',round(np.mean(al)),'+-',round(np.std(al)),f'({100*np.mean(al)/d:.2f}%)','full fixes',[(round(q['miss']),round(q['side'])) for q in out['photos'] if q['session']==k and 'miss' in q])
    # the whole trip, looking back with every photo
    p=H[-1]; g=np.arange(st[0],ends[-1],1800.); X,V=p.at(g); e=np.array([np.linalg.norm(x[:3]-T(t)) for x,t in zip(X,g)]); out['smooth']=dict(median=float(np.median(e)),p95=float(np.percentile(e,95)),max=float(e.max()),inside=float(np.mean([(x[:3]-T(t))@np.linalg.solve(v,x[:3]-T(t))<7.815 for x,v,t in zip(X,V,g)]))); print('whole trip, every photo:',out['smooth'])
    Tm=lambda b,t0,t1:min(((t,np.linalg.norm(T(t)-sky.body(b,t))) for t in np.arange(t0,t1,2.)),key=lambda v:v[1])
    fb=(ends[2]+3600*14,ends[2]+3600*30); tr=Tm('moon',*fb)
    for k in (2,3,5):
        q=H[k].at([ends[2]],False)[0]; s=lowest(fine(q,ends[2],fb[1]).sol,'moon',*fb); r=dict(k=k,t=s[0],h=s[1]-1737.4,t_true=tr[0],h_true=tr[1]-1737.4); out.setdefault('flyby',[]).append(r); print('flyby from',k,'height',round(r['h']),'NASA',round(r['h_true']),'time off s',round(r['t']-r['t_true']))
    q=H[-1].at([ends[-1]],False)[0]; s=lowest(fine(q,ends[-1],ends[-1]+9*3600).sol,'earth',ends[-1]+3600*5,ends[-1]+9*3600)
    tt=ends[-1]; xt=np.r_[T(tt),(T(tt+5)-T(tt-5))/10]; st_=lowest(fine(xt,tt,tt+9*3600).sol,'earth',tt+3600*5,tt+9*3600); out['perigee']=dict(h=s[1]-6371,h_true=st_[1]-6371,t=s[0],t_true=st_[0]); print('lowest point of return path',out['perigee'],'time off s',round(s[0]-st_[0]))
    json.dump(out,open('data/score.json','w'),indent=1)
