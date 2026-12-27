"""Scores photos plus radio once against NASA's path. Writes data/score_fused.json."""
from fuse import *; import truth, score, os
if not os.path.exists('FROZEN2'): raise SystemExit('Lock the method first')
S=truth.load(True); T=lambda t:truth.at(t,S); H=pickle.load(open('scratch/hist.pkl','rb')); out={}
for name,use in (('both',('photo','radio')),):
    O=run(H,use); pickle.dump(O,open('scratch/fused.pkl','wb')); out[name]=[]
    for i,(kind,t,z) in enumerate(O):
        for lab,q in (('end',t),)+((('next',O[i+1][1]),) if i+1<len(O) else ()):
            X,V=z.at([q]); e=X[0,:3]-T(q); m=float(e@np.linalg.solve(V[0],e)); p=max((h for h in H if h.S[-1][-1]['t']<=q+1),key=lambda h:h.S[-1][-1]['t']); pe=float(np.linalg.norm(p.at([q],False)[0,:3]-T(q)))
            r=dict(kind=kind,t=t,at=q,lab=lab,miss=float(np.linalg.norm(e)),sigma=float(np.sqrt(np.trace(V[0]))),inside=m<7.815,maha2=m,photo_only=pe,speed=float(1e3*np.linalg.norm(X[0,3:]-(T(q+5)-T(q-5))/10))); out[name].append(r); print(R_t(t),kind,lab,f"miss {r['miss']:.0f} km, expected {r['sigma']:.0f}, inside {r['inside']} ({m:.1f}), photos alone {pe:.0f}, speed off {r['speed']:.1f} m/s")
z=O[-1][2]; g=np.arange(H[0].S[0][0]['t'],O[-1][1],1800.); X,V=z.at(g); e=[np.linalg.norm(x[:3]-T(t)) for x,t in zip(X,g)]; out['smooth']=dict(median=float(np.median(e)),p95=float(np.percentile(e,95)),max=float(max(e)),inside=float(np.mean([(x[:3]-T(t))@np.linalg.solve(v,x[:3]-T(t))<7.815 for x,v,t in zip(X,V,g)]))); print('whole trip',out['smooth'])
t2=H[2].S[-1][-1]['t']; fb=(t2+14*3600,t2+30*3600); tr=min(((t,np.linalg.norm(T(t)-sky.moon(t))) for t in np.arange(*fb,2.)),key=lambda v:v[1]); k=[i for i,(a,t,_) in enumerate(O) if t<fb[0]][-1]
q=O[k][2].at([O[k][1]],False)[0]; s=score.lowest(score.fine(q,O[k][1],fb[1]).sol,'moon',*fb); out['flyby']=dict(made=O[k][1],h=float(s[1]-1737.4),h_true=float(tr[1]-1737.4),off=float(s[0]-tr[0])); print('flyby',R_t(O[k][1]),out['flyby'])
e=O[-1][1]; q=z.at([e],False)[0]; s=score.lowest(score.fine(q,e,e+9*3600).sol,'earth',e+5*3600,e+9*3600); x=np.r_[T(e),(T(e+5)-T(e-5))/10]; w=score.lowest(score.fine(x,e,e+9*3600).sol,'earth',e+5*3600,e+9*3600); out['low']=dict(h=float(s[1]-6371),h_true=float(w[1]-6371)); print('lowest point',out['low'])
json.dump(out,open('data/score_fused.json','w'),indent=1,default=float)
