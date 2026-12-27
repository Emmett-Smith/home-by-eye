"""Lens calibration from the April 2 star photos: focal length, centre, distortion, all from matched stars."""
import numpy as np, json
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation as Ro
from stars import *; import solve
def project(p,v):  # v: unit vectors in camera frame -> pixels.  p = f, cx, cy, k1, k2, p1, p2
    f,cx,cy,k1,k2,p1,p2=p; x,y=v[:,0]/v[:,2],v[:,1]/v[:,2]; r=x*x+y*y; g=1+k1*r+k2*r*r
    return np.column_stack([cx+f*(x*g+2*p1*x*y+p2*(r+2*x*x)),cy+f*(y*g+p1*(r+2*y*y)+2*p2*x*y)])
def unproject(p,xy):
    f,cx,cy,k1,k2,p1,p2=p; X=(xy[:,0]-cx)/f; Y=(xy[:,1]-cy)/f; x,y=X.copy(),Y.copy()
    for _ in range(8): r=x*x+y*y; g=1+k1*r+k2*r*r; x,y=(X-2*p1*x*y-p2*(r+2*x*x))/g,(Y-p1*(r+2*y*y)-2*p2*x*y)/g
    v=np.column_stack([x,y,np.ones(len(x))]); return v/np.linalg.norm(v,axis=1)[:,None]
if __name__=='__main__':
    import os,sys
    F=[i for i in range(34)]; hot=np.load('scratch/hot.npy'); S=[]
    for i in F:
        s=spots(load(i),hot); S.append(s)
    fits=[solve.lost(s[:,:2],7260) for s in S]; print([f[0] for f in fits])
    ok=[k for k in range(len(F)) if fits[k][0]>=14]; p=np.array([7262,1295.5,1023.5,0,0,0,0.]); R={k:Ro.from_matrix(fits[k][1]) for k in ok}
    for it,(tol,mm) in enumerate([(12,6),(5,6.5),(2.5,7),(1.5,7),(1.2,7)]):
        A=[];B=[];K=[];nin=[]
        for a,k in enumerate(ok):
            u=unproject(p,S[k][:,:2]); w=R[k].inv().apply(u); mx=(solve.M<mm).sum(); d,j=solve.T.query(w); g=(d<tol/p[0])&(j<mx)
            A.append(S[k][g][:,:2]);B.append(solve.V[j[g]]);K.append(np.full(g.sum(),a)); nin.append(int(g.sum()))
        A=np.vstack(A);B=np.vstack(B);K=np.concatenate(K); R0=Ro.from_matrix(np.array([R[k].as_matrix() for k in ok]))
        def res(q):
            pp=np.r_[q[0]*1000,q[1]*100,q[2]*100,q[3:7]]; rr=Ro.from_rotvec(q[7:].reshape(-1,3)*1e-3)*R0; return (project(pp,rr[K].apply(B))-A).ravel()
        from scipy.sparse import lil_matrix
        J=lil_matrix((2*len(K),7+3*len(ok)),dtype=int); J[:,:7]=1
        for c in range(3): J[2*np.arange(len(K)),7+3*K+c]=1; J[2*np.arange(len(K))+1,7+3*K+c]=1
        s=least_squares(res,np.r_[p[0]/1000,p[1]/100,p[2]/100,p[3:],np.zeros(3*len(ok))],loss='soft_l1',f_scale=.3,jac_sparsity=J,x_scale='jac'); q=s.x
        p=np.r_[q[0]*1000,q[1]*100,q[2]*100,q[3:7]]; rr=Ro.from_rotvec(q[7:].reshape(-1,3)*1e-3)*R0
        for a,k in enumerate(ok): R[k]=rr[a]
        e=res(q).reshape(-1,2); print(it,len(K),'px rms',np.sqrt((e**2).mean(0)).round(3),'median',np.median(np.hypot(*e.T)).round(3),p.round(5))
    np.savez('scratch/cal_fit.npz',e=e,A=A,K=K)
    json.dump(dict(p=list(p),stars=len(K),frames=len(ok),median_px=float(np.median(np.hypot(*e.T)))),open('data/camera.json','w'),indent=1)
    rad=np.hypot(A[:,0]-p[1],A[:,1]-p[2]); 
    for lo,hi in ((0,400),(400,800),(800,1200),(1200,1700)): g=(rad>=lo)&(rad<hi); u=(A[g]-p[1:3])/rad[g][:,None]; print(lo,g.sum(),'radial mean',(e[g]*u).sum(1).mean().round(3))
    q=np.array([R[k].as_quat() for k in ok]); w=[(R[ok[a+1]]*R[ok[a]].inv()).magnitude()*57.3 for a in range(len(ok)-1)]; print('turn per frame deg',np.round(w,2))
