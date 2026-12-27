"""Works out where the camera points from star positions alone, with no first guess (and, the first time, no lens data)."""
import numpy as np
from scipy.spatial import cKDTree
import catalog
C=(1295.5,1023.5)
import sky
V,M,N=catalog.load(7.5); V=sky.seen(V); T=cKDTree(V); nb=int((M<4.8).sum())
_i,_j=np.triu_indices(nb,1); _d=np.sqrt(np.maximum(0,2-2*np.einsum('ij,ij->i',V[_i],V[_j]))); _k=np.argsort(_d); _i,_j,_d=_i[_k],_j[_k],_d[_k]
def rays(xy,f): 
    p=np.column_stack([(xy[:,0]-C[0])/f,(xy[:,1]-C[1])/f,np.ones(len(xy))]); return p/np.linalg.norm(p,axis=1)[:,None]
def triad(a,b):
    x=a/np.linalg.norm(a,axis=-1,keepdims=True); z=np.cross(a,b); z=z/np.linalg.norm(z,axis=-1,keepdims=True); return np.stack([x,np.cross(z,x),z],-1)
def lost(xy,f,tol=.004,nb_im=7,nv=20,need=9,px=14):
    """xy brightest first. Returns (matches, rotation sky->camera) or None."""
    r=rays(xy[:nv],f); best=(0,None)
    for s in range(1,2*nb_im-2):
        for a in range(max(0,s-nb_im+1),(s+1)//2):
            b=s-a
            if b>=min(nb_im,len(r)): continue
            d=np.linalg.norm(r[a]-r[b])
            if d<.03: continue
            lo,hi=np.searchsorted(_d,[d*(1-tol)-3/f,d*(1+tol)+3/f]); 
            if hi-lo>40000: continue
            I=np.r_[_i[lo:hi],_j[lo:hi]]; J=np.r_[_j[lo:hi],_i[lo:hi]]
            A=triad(V[I],V[J]); B=triad(r[a][None],r[b][None])[0]; Q=np.einsum('nij,kj->nik',A,B)  # camera->sky
            # quick test on third and fourth stars, then all
            c=[q for q in range(min(6,len(r))) if q not in(a,b)][:3]; ok=np.zeros(len(Q),int)
            for q in c: ok+=T.query(Q@r[q],distance_upper_bound=px/f)[0]<px/f
            for h in np.nonzero(ok>=2)[0]:
                n=int((T.query(r@Q[h].T,distance_upper_bound=px/f)[0]<px/f).sum())
                if n>best[0]: best=(n,Q[h].T)
            if best[0]>=need: return best
    return best
if __name__=='__main__':
    import sys,time; from stars import *
    fr=(0,8,16,24,32); a=[load(i) for i in fr]; mn=np.median(a,0); hot=(mn-nd.median_filter(mn,5))>6
    S=[spots(im,hot)[:,:2] for im in a]; np.save('scratch/hot.npy',hot); t=time.time()
    for f in np.exp(np.arange(np.log(3000),np.log(25000),.008)):
        q=[lost(s,f)[0] for s in S[1:3]]
        if max(q)>=8: print(round(f),q,round(time.time()-t))
