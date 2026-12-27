"""Packs the results and a few photos for the page."""
import pickle, json, numpy as np
from PIL import Image
from filter import *; import truth
from limb import outline
from calibrate import project; import solve
H=pickle.load(open('scratch/hist.pkl','rb')); S=truth.load(True); T=lambda t:truth.at(t,S); f=lambda v,n=1:np.round(np.asarray(v,float),n).tolist()
W=sessions(); t0=H[0].S[0][0]['t']; end=S[-1][1]; ses=[]; ph=[]
def pic(i,kind,k):
    im=load_(i); L=LI.get(i); a=im.astype(float)
    if kind=='disk': a=255*(np.clip(a-2,0,255)/253)**.8; Image.fromarray(a.astype('uint8')).save(f'web/photos/{i}.jpg',quality=72,optimize=True)
    else:
        a=np.array(Image.fromarray(im).resize((1296,1024),Image.BOX)).astype(float) if 0 else a.reshape(1024,2,1296,2).max((1,3)); lo=np.percentile(a,2); a=255*np.clip((a-lo)/(255-lo),0,1)**.75; Image.fromarray(a.astype('uint8')).save(f'web/photos/{i}.jpg',quality=62,optimize=True)
from stars import load as _l
load_=lambda i:_l(i).astype('uint8')
for k,(p,I) in enumerate(zip(H,W)):
    M={m['i']:m for m in p.S[-1]}; b=p.S[-1][0]['b']; disks=[m for m in p.S[-1]]; ex=[m['i'] for m in disks if m['star']]; pick=sorted(set([disks[0]['i'],disks[len(disks)//2]['i'],disks[-1]['i']]+ex)); near=[i for i in AT if AT[i].get('q') and I[0]-6<=i<=I[-1]+2 and any(abs(AT[i]['t']-AT[j]['t'])<12 for j in ex)]
    near=near[:: max(1,len(near)//4)] if near else []
    for i in sorted(pick+near):
        q=dict(i=i,k=k,t=round(AT[i]['t']-t0),kind='disk' if i in M else 'stars')
        if i in M:
            L=LI[i]; m=M[i]; r=locate(i,b,pointing(m['t'])[0] if m['star'] else (pointing(m['t'])[0] or Ro.identity()),0) if 0 else None
            q.update(d=round(m['d']),true=round(float(np.linalg.norm(T(m['t'])-sky.body(b,m['t'])))),ring=f(outline(np.array(L['c']),L['rho'],np.linspace(0,2*np.pi,73)[:-1])),edge=f(np.array(L['xy'])[::12]),cen=f(L['cen']),rpx=round(L['rpx'],2)); pic(i,'disk',k)
        else: q['stars']=AT[i]['stars'][:26]; q['n']=AT[i]['n']; pic(i,'stars',k)
        ph.append(q)
    ses.append(dict(b=b,a=round(I and AT[I[0]]['t']-t0),z=round(AT[I[-1]]['t']-t0),n=len(I),mis=[],))
# path as known at each moment, from photos so far
sc=json.load(open('data/score.json')); track=[]
def rows(p,ts,k):
    X,V=p.at(ts)
    for t,x,v in zip(ts,X,V):
        track.append([round(t-t0),k]+f(x[:3],0)+f(np.linalg.cholesky(v).ravel(),0)+[round(float(np.linalg.norm(x[:3]-T(t))),1)])
for k,p in enumerate(H):
    a=p.S[-1][-1]['t']; b=H[k+1].S[-1][0]['t'] if k+1<len(H) else end-60; rows(p,np.r_[np.arange(a,b,1200.),b],k)
# the same, with the radio telescope added
import fuse
O=pickle.load(open('scratch/fused.pkl','rb')); sf=json.load(open('data/score_fused.json')); photo=track; track=[]
for i,(kind,a,z) in enumerate(O):
    k=max(j for j,p in enumerate(H) if p.S[-1][-1]['t']<=a+1); b=O[i+1][1] if i+1<len(O) else end-60
    nx=H[k+1].S[-1][0]['t'] if k+1<len(H) else end-60; b=min(b,nx) if a<nx else a+1; ts=np.unique(np.r_[np.arange(a,b,1200.),b]); rows(z,ts,k)
radio2,track=track,photo; passes=[[round(b['a']-t0),round(b['b']-t0)] for b in fuse.blocks(H) if b['kind']=='radio' and b['a']>t0]
g=np.arange(t0-19*3600,end,900.); g=g[(g>S[2][0])]; X=H[-1].at(np.arange(t0,H[-1].S[-1][-1]['t'],1200.),False)[:,:3]
u=np.array([sky.sun(t)/np.linalg.norm(sky.sun(t)) for t in g[::12]])
out=dict(track2=radio2,passes=passes,radio=dict(ends=[next(r['miss'] for r in sf['both'] if r['kind']=='photo' and r['lab']=='end' and abs(r['t']-p.S[-1][-1]['t'])<2) for p in H],smooth=sf['smooth'],flyby=sf['flyby'],low=sf['low']),t0=t0,photos=ph,sessions=ses,track=track,true=[[round(t-t0)]+f(T(t),0) for t in g],moon=[[round(t-t0)]+f(sky.moon(t),0) for t in g],sun=[[round(t-t0)]+f(v,4) for t,v in zip(g[::12],u)],best=f(X,0),end=round(end-t0),score=dict(filter=sc['filter'],smooth=sc['smooth'],flyby=sc['flyby'],coast=sc['coast'],photos=sc['photos']))
P0=dict(f=P[0],p=P.tolist()); out['cam']=P0
json.dump(out,open('web/data.json','w'),default=float); s=json.dumps(out,default=float,separators=(',',':')); open('web/data.js','w').write('window.D='+s); print(len(s),len(ph),[ (q['i'],q['kind']) for q in ph])
