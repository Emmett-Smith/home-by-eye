"""Turns one photo's edge points into a position: how far, and with stars, in which direction."""
import numpy as np, json
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation as Ro
from calibrate import unproject; import sky
P=np.array(json.load(open('data/camera.json'))['p'])
AT={r['i']:r for r in json.load(open('data/attitude.json'))}; LI={r['i']:r for r in json.load(open('data/limb.json'))}
star=[r for r in AT.values() if r.get('q')]; ts=np.array([r['t'] for r in star])
def pointing(t):
    """Camera pointing at time t. Exact flag is true when star photos within 12 s bracket it."""
    L=np.nonzero((ts<=t)&(ts>t-11))[0]; H=np.nonzero((ts>t)&(ts<t+11))[0]
    if len(L) and len(H):
        a,b=L[-1],H[0]; qa=Ro.from_quat(star[a]['q']); w=(Ro.from_quat(star[b]['q'])*qa.inv()).as_rotvec(); Q=Ro.from_rotvec(w*(t-ts[a])/(ts[b]-ts[a]))*qa
        v=[] # how much the drift changes nearby: small thrusters fire and kink it, so trust the in-between pointing less
        for c in range(max(a-3,0),min(b+4,len(ts)-1)):
            if ts[c+1]-ts[c]<=11 and abs(ts[c]-t)<35: v.append((Ro.from_quat(star[c+1]['q'])*Ro.from_quat(star[c]['q']).inv()).as_rotvec()[:2]*P[0]/(ts[c+1]-ts[c]))
        v=np.array(v); gap=min(t-ts[a],ts[b]-t); near=np.sqrt(((v-np.median(v,0))**2).sum(1).max()/2) if len(v)>2 else np.linalg.norm(v[0])/2
        return Q,True,float(np.hypot(.4,.5*gap*near))        # last: likely pointing error, pixels
    a=np.nonzero(ts<=t)[0]; b=np.nonzero(ts>=t)[0]
    if len(a) and len(b) and ts[b[0]]-ts[a[-1]]<3000:
        q0,q1=Ro.from_quat(star[a[-1]]['q']),Ro.from_quat(star[b[0]]['q']); s=(t-ts[a[-1]])/(ts[b[0]]-ts[a[-1]]); return Ro.from_rotvec((q1*q0.inv()).as_rotvec()*s)*q0,False,None
    j=np.abs(ts-t).argmin(); return (Ro.from_quat(star[j]['q']),False,None) if abs(ts[j]-t)<3000 else (None,False,None)
def aim(Q,c,want):
    """Turn a rough pointing by the smallest amount that puts the world where the photo shows it."""
    v=Q.apply(want); a=np.cross(v,c); s=np.linalg.norm(a); return Ro.from_rotvec(a/s*np.arctan2(s,v@c))*Q if s>1e-12 else Q
def locate(i,b,Q,air=0.,sunmin=10,want=None):
    """Position relative to world b (km, J2000), fitting the flattened outline to the sunlit edge points."""
    L=LI[i]; t=AT[i]['t']; xy=np.array(L['xy']); u=unproject(P,xy); c=np.array(L['c']); A=sky.shape(b,air); R=1737.4 if b=='moon' else 6371.+air
    if want is not None: Q=aim(Q,c,want)
    s=sky.true(Q.inv().apply(u)); d0=R/np.sin(L['rho']); X=-sky.true(Q.inv().apply(c[None]))[0]*d0; S=sky.sun(t)-sky.body(b,t); S/=np.linalg.norm(S); keep=np.ones(len(s),bool)
    for it in range(4):
        n=X[None]+s*(-(s@X))[:,None]; n/=np.linalg.norm(n,axis=1)[:,None]; el=np.degrees(np.arcsin(n@S))   # height of the Sun at each edge point
        lim=min(sunmin,.4*el.max()); k=keep&(el>lim); e1=np.cross(X,[0,0,1.]); e1/=np.linalg.norm(e1); e2=np.cross(X,e1); e2/=np.linalg.norm(e2)
        def f(q,m=k):
            Y=X+d0*(q[0]*e1+q[1]*e2)+q[2]*X; sA=s[m]@A; F=(sA@Y)**2-(Y@A@Y-1)*(sA*s[m]).sum(1); G=2*(sA@Y)[:,None]*(A@Y)-2*(Y@A@Y-1)*sA; G-=(G*s[m]).sum(1)[:,None]*s[m]; return F/np.linalg.norm(G,axis=1)*P[0]
        r=least_squares(f,[0,0,0],loss='soft_l1',f_scale=.3,x_scale=[1e-4,1e-4,1e-3]); q=r.x; X=X+d0*(q[0]*e1+q[1]*e2)+q[2]*X; res=f([0,0,0],np.ones(len(s),bool)); keep=np.abs(res)<max(.8,3*np.median(np.abs(res[k])))
    m=keep&(el>lim); return dict(X=X,d=float(np.linalg.norm(X)),rms=float(np.sqrt((res[m]**2).mean())),n=int(m.sum()),res=res,el=el,m=m,phase=float(np.degrees(np.arccos(X@S/np.linalg.norm(X)))))
def cusp_axis(L):
    """Direction of the Sun in the photo, from the bright outline itself: the axis of symmetry of the crescent (pixels, unit)."""
    v=np.array(L['light']); return v/np.linalg.norm(v)
def sun_pointing(i,want,S):
    """No stars: build the pointing from where the world must be (want) and which side is sunlit."""
    L=LI[i]; c=np.array(L['c']); l=cusp_axis(L); q=np.array(L['cen'])+30*l; u=unproject(P,q[None])[0]
    def tri(a,b): x=a/np.linalg.norm(a); z=np.cross(a,b); z/=np.linalg.norm(z); return np.column_stack([x,np.cross(z,x),z])
    return Ro.from_matrix(tri(c,u)@tri(sky.seen(want),S).T)
