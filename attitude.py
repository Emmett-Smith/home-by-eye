"""Which way the camera pointed in every photo that shows stars. No first guess: each photo is solved from scratch, then refined."""
import numpy as np, json, sys
from multiprocessing import Pool
from datetime import datetime
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation as Ro
from stars import *; import solve; from calibrate import project,unproject
P=np.array(json.load(open('data/camera.json'))['p']) if __import__('os').path.exists('data/camera.json') else None
t=np.array([datetime.fromisoformat(r['utc'].strip()[:-1]+'+00:00').timestamp() for r in R])
def one(i):
    im=load(i); sat=int((im>=250).sum()); med=float(np.median(im)); out=dict(i=i,t=t[i],sat=sat,med=med)
    if sat>5e6: return dict(out,kind='white')
    if med<5: return dict(out,kind='disk')
    if sat<20000: kind='stars'
    else: kind='glare'
    hot=np.load('scratch/hot.npy'); mask=None
    if kind=='glare': mask=nd.binary_dilation(nd.uniform_filter((im>200).astype(np.float32),9)[::4,::4]>.3,iterations=6).repeat(4,0).repeat(4,1)
    # frame corners show the lens housing
    Y,X=np.mgrid[:2048:1,:2592:1]; edge=np.hypot(X-1296,Y-1024)>1560; mask=edge if mask is None else mask|edge
    s=spots(im,hot,mask=mask); 
    if len(s)<6: return dict(out,kind=kind,n=0)
    s=s[s[:,4]<.75]; u=unproject(P,s[:,:2]); xy=np.column_stack([u[:,0]/u[:,2]*P[0]+solve.C[0],u[:,1]/u[:,2]*P[0]+solve.C[1]])
    n,Q=solve.lost(xy,P[0],tol=.0008,nb_im=12,nv=30,need=12,px=4)
    if Q is None or n<8: return dict(out,kind=kind,n=0,seen=len(s),raw=s[:,:3].tolist())
    return refine(out,kind,s,u,Ro.from_matrix(Q))
def refine(out,kind,s,u,Q):
    for tol,mm in ((8,6),(4,6),(2,7),(1.2,7.5),(1.,7.5)):
        d,j=solve.T.query(Q.inv().apply(u)); g=(d<tol/P[0])&(solve.M[j]<mm)
        r=least_squares(lambda w:(project(P,(Ro.from_rotvec(w)*Q).apply(solve.V[j[g]]))-s[g,:2]).ravel(),np.zeros(3),loss='soft_l1',f_scale=.3,x_scale=1e-4); Q=Ro.from_rotvec(r.x)*Q
    e=np.hypot(*(r.fun.reshape(-1,2).T)); C=np.linalg.inv(r.jac.T@r.jac)*np.median(e**2)
    return dict(out,kind=kind,n=int(g.sum()),q=Q.as_quat().tolist(),px=float(np.median(e)),sd=np.sqrt(np.diag(C)).tolist(),seen=len(s),
        stars=[[round(float(a),1),round(float(b),1),str(solve.N[k]),float(solve.M[k])] for (a,b),k in zip(s[g,:2],j[g])][:40])
def nudge(r,Q0):
    """A photo whose brightest spots were not stars: start from the neighbour's pointing and find the shift most stars agree on."""
    s=np.column_stack([np.array(r['raw']),np.zeros(len(r['raw'])),np.zeros(len(r['raw']))]); u=unproject(P,s[:,:2]); V=solve.V[solve.M<6.3]; c=Q0.apply(V); k=c[:,2]>.97; a=project(P,c[k])
    best=(0,None)
    for roll in np.radians(np.arange(-1.2,1.21,.1)):
        W=Ro.from_rotvec([0,0,roll])*Q0; a=project(P,W.apply(V[k])); D=(s[:,None,:2]-a[None]).reshape(-1,2); D=D[(np.abs(D)<260).all(1)]
        H,_,_=np.histogram2d(D[:,0],D[:,1],bins=130,range=[[-260,260]]*2); H=nd.uniform_filter(H,2)*4; m=np.unravel_index(H.argmax(),H.shape)
        if H.max()>best[0]: best=(H.max(),Ro.from_rotvec([-(m[1]*4-262)/P[0],(m[0]*4-262)/P[0],0])*W)
    if best[0]<14: return r
    o=refine({k:r[k] for k in('i','t','sat','med')},r['kind'],s,u,best[1]); o['votes']=float(best[0]); return o if o['n']>=25 and o['px']<.4 else r
if __name__=='__main__':
    with Pool(3) as p: o=p.map(one,range(len(R)),chunksize=4)
    for sweep in range(6):
        for k,r in enumerate(o):
            if r.get('n')==0 and 'raw' in r:
                for q in sorted((x for x in o if x.get('q') and abs(x['t']-r['t'])<40),key=lambda x:abs(x['t']-r['t']))[:2]:
                    r=nudge(r,Ro.from_quat(q['q'])); o[k]=r
                    if r['n']: break
    for r in o: r.pop('raw',None)
    json.dump(o,open('data/attitude.json','w'))
    import collections; print(collections.Counter((r['kind'],r['n']>0 if 'n' in r else None) for r in o))
    for r in o:
        if r['kind']=='glare' or (r['kind']=='stars' and r['i']>33): print(r['i'],R[r['i']]['utc'][5:19],r['kind'],r.get('seen'),r['n'],round(r.get('px',9),2),[round(x*2.06e5,1) for x in r.get('sd',[])])
