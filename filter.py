"""Finds the whole flight path from the photos: gravity of Earth, Moon and Sun, plus what each photo says.
At every photo session it uses only the photos taken so far. No starting position is given."""
import numpy as np, json, sys
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation as Ro
from fix import *; import sky
BLUR,AIR,SUNMIN=.48,14.1,16      # Earth's visible edge: set on the practice days (scratch/t7.py)
MBLUR,MSUN=.2,10                 # the Moon has no air; blur is a guess with a wide allowance
SB,SD,SF,SV=.3,.3,.06,1e-3       # allowances: edge bias per session (pixels), pointing bias (pixels), photo-to-photo edge noise, unknown small burns between sessions (km/s)
G=sky.GM; J2=1.08263e-3
DT=200.; T0=1775100000.; _N=4600; _h=T0+np.arange(2*_N)*DT/2; _MO=sky.moon(_h); _SU=sky.sun(_h)      # tables at every half step
def acc(X,j):
    """Pull on many paths at once (rows of X) at half-step number j."""
    r=X[:,:3]; m,s=_MO[j],_SU[j]; rr=(r*r).sum(1); q=rr**-1.5; a=-G['earth']*r*q[:,None]; k=1.5*J2*G['earth']*6378.137**2*rr**-2.5; z=5*r[:,2]**2/rr; a-=(k[:,None]*r)*np.stack([1-z,1-z,3-z],1)
    for g,b in ((G['moon'],m),(G['sun'],s)): d=r-b; a-=g*(d*((d*d).sum(1)**-1.5)[:,None]+b*(b@b)**-1.5)
    return np.hstack([X[:,3:],a])
def coast(X,k0,k1):
    """Runge-Kutta from grid step k0 to k1 (either way). Returns every step."""
    out=[X]; sgn=1 if k1>=k0 else -1; h=DT*sgn
    for k in range(k0,k1,sgn):
        j=2*k; a=acc(X,j); b=acc(X+h/2*a,j+sgn); c=acc(X+h/2*b,j+sgn); d=acc(X+h*c,j+2*sgn); X=X+h/6*(a+2*b+2*c+d); out.append(X)
    return np.array(out)
def grid(t): return int(round((t-T0)/DT))
def paths(X0,k0,dv,kg,ts):
    """Positions and speeds of many paths at times ts. dv: pushes, one row per path; kg: their grid steps."""
    ts=np.asarray(ts,float); lo=min(k0,int((ts.min()-T0)//DT)); hi=max(k0,int((ts.max()-T0)//DT)+1); Y=np.zeros((hi-lo+1,len(X0),6)); Y[lo-lo:k0-lo+1]=coast(X0,k0,lo)[::-1]; k=k0; X=X0; J=[]
    for g,kk in enumerate(list(kg)+[hi]):
        kk=min(kk,hi)
        if kk>k: Y[k-lo:kk-lo+1]=coast(X,k,kk); X=Y[kk-lo].copy(); k=kk
        if g<len(kg) and kg[g]<hi: X=X.copy(); X[:,3:]+=dv[:,g]; J.append((kk-lo,X.copy()))
    i=np.clip(((ts-T0)//DT).astype(int)-lo,0,len(Y)-2); u=((ts-T0)/DT-lo-i)[:,None,None]; A=Y[i].copy(); B=Y[i+1]
    for kk,X in J: A[i==kk]=X      # just after a push the speed differs
    p0,p1,v0,v1=A[...,:3],B[...,:3],A[...,3:]*DT,B[...,3:]*DT; u2,u3=u*u,u*u*u
    p=(2*u3-3*u2+1)*p0+(u3-2*u2+u)*v0+(3*u2-2*u3)*p1+(u3-u2)*v1; v=((6*u2-6*u)*(p0-p1)+(3*u2-4*u+1)*v0+(3*u2-2*u)*v1)/DT; return np.concatenate([p,v],-1)
def sessions():
    I=[i for i in LI if AT[i]['t']>1775200000 and i>=163]; out=[[I[0]]]
    for a,b in zip(I,I[1:]):
        if AT[b]['t']-AT[a]['t']>3600: out.append([])
        out[-1].append(b)
    return out
def measure(I,b,want=None):
    """One session as measurements relative to world b. want(t): expected position, used only for roughly orienting star-free photos."""
    M=[]; plain=[i for i in I if not pointing(AT[i]['t'])[1]]; plain=[plain[k] for k in np.unique(np.linspace(0,len(plain)-1,10).round().astype(int))] if plain else []
    for i in sorted(set(plain)|(set(I)-set(j for j in I if not pointing(AT[j]['t'])[1]))):
        t=AT[i]['t']; Q,ex,rate=pointing(t); w=None
        if not ex and want is not None:
            X=want(t)-sky.body(b,t); w=-X/np.linalg.norm(X)
            if Q is None: S=sky.sun(t)-sky.body(b,t); Q=sun_pointing(i,w,S/np.linalg.norm(S)); w=None
        if Q is None: continue
        k=LI[i]['rho']; air=AIR+BLUR*6371/(np.sin(k)*P[0]) if b=='earth' else 0
        r=locate(i,b,Q,air,SUNMIN if b=='earth' else MSUN,want=w)
        if b=='moon': r['d']*=1+MBLUR/(LI[i]['rpx']); r['X']*=1+MBLUR/(LI[i]['rpx'])
        if r['n']<80: continue
        M.append(dict(i=i,t=t,b=b,X=r['X'],d=r['d'],star=ex,rate=rate or 0,rpx=LI[i]['rpx'],rms=r['rms'],n=r['n'],phase=r['phase']))
    return M
class Path:
    """Least squares over everything seen so far. Unknowns: start position and speed, a small push in each gap, and edge/pointing bias per session."""
    def __init__(s,x0,t0,k0=None):
        s.k0=grid(t0) if k0 is None else k0; s.x0=np.array(x0,float); s.S=[]; s.dv=[]; s.kg=[]
        if k0 is None: s.x0[:3]+=s.x0[3:]*(T0+s.k0*DT-t0)
    def copy(s): z=Path(s.x0,0,s.k0); z.S=list(s.S); z.dv=[v.copy() for v in s.dv]; z.kg=list(s.kg); return z
    def add(s,M):
        if s.S: s.kg.append(grid((s.S[-1][-1]['t']+M[0]['t'])/2)); s.dv.append(np.zeros(3))
        s.S.append(M)
    def spread(s,ts):
        """Path at ts, and how it changes with each unknown."""
        n=len(s.dv); K=6+3*n; hx=np.r_[np.full(3,1.),np.full(3,1e-4)]; X0=np.repeat(s.x0[None],K+1,0); D=np.repeat(np.array(s.dv).reshape(1,n,3),K+1,0)
        for k in range(6): X0[k+1,k]+=hx[k]
        for k in range(3*n): D[k+7,k//3,k%3]+=1e-4
        Y=paths(X0,s.k0,D,s.kg,ts); return Y[:,0],((Y[:,1:]-Y[:,:1])/np.r_[hx,np.full(3*n,1e-4)][None,:,None]).transpose(0,2,1)
    def solve(s,iters=8):
        n=len(s.dv); K=6+3*n; nb=3*len(s.S); A=[(m,j) for j,M in enumerate(s.S) for m in M]; ts=[m['t'] for m,_ in A]; bias=np.zeros(nb); last=1e99
        for it in range(iters):
            X,J=s.spread(ts); R=[];H=[]
            for c,(m,j) in enumerate(A):
                Y=X[c,:3]-sky.body(m['b'],m['t']); d=np.linalg.norm(Y); w=Y/d; g=m['rpx']/m['d']/SF; h=np.zeros(K+nb); h[:K]=g*(w@J[c,:3]); h[K+3*j]=SB/SF; R.append((d-m['d'])*g+bias[3*j]*SB/SF); H.append(h)
                if m['star']:
                    u=m['X']/m['d']; e1=np.cross(u,[0,0,1.]); e1/=np.linalg.norm(e1); e2=np.cross(u,e1); sg=np.hypot(.3,m['rate'])
                    for q,e in enumerate((e1,e2)): h=np.zeros(K+nb); h[:K]=(e-(e@w)*w)@J[c,:3]/d*P[0]/sg; h[K+3*j+1+q]=SD/sg; H.append(h); R.append(((w@e)*P[0]+bias[3*j+1+q]*SD)/sg)
            s.nres=len(R)
            for k in range(3*n): h=np.zeros(K+nb); h[6+k]=1/SV; H.append(h); R.append(s.dv[k//3][k%3]/SV)
            for k in range(nb): h=np.zeros(K+nb); h[K+k]=1; H.append(h); R.append(bias[k])
            R,H=np.array(R),np.array(H); s.cost=float(R@R); sc=1/np.linalg.norm(H,axis=0); U,z,Vt=np.linalg.svd(H*sc,full_matrices=False); s.C=(Vt.T/z**2)@Vt*np.outer(sc,sc)
            if abs(last-s.cost)<1e-3*(1+s.cost): break
            last=s.cost; dx=-sc*(Vt.T@((U.T@R)/z)); s.x0=s.x0+dx[:6]; s.dv=[v+q for v,q in zip(s.dv,dx[6:K].reshape(-1,3))]; bias=bias+dx[K:]
        s.bias=bias.reshape(-1,3); return s
    def at(s,ts,cov=True):
        """Path and its uncertainty (3x3, km^2) at times ts."""
        X,J=s.spread(ts)
        if not cov: return X
        K=J.shape[2]; V=J[:,:3]@s.C[:K,:K]@J[:,:3].transpose(0,2,1); dt=np.maximum(0,np.asarray(ts)-s.S[-1][-1]['t'])/2; return X,V+(SV*dt)[:,None,None]**2*np.eye(3)     # an unseen push may come after the last photo
def run(log=print,upto=None):
    W=sessions(); M=measure(W[0],'earth'); hist=[]
    # first guess of position and speed from the first session's star fixes; which world it is, is tested below
    f=[m for m in M if m['star']]; a,b=f[0],f[-1]; g0=np.r_[b['X'],(b['X']-a['X'])/(b['t']-a['t'])]; p=Path(g0,b['t']); want=lambda t:b['X']; M=measure(W[0],'earth',want); p.add(M); p.solve(); hist.append(p)
    for I in W[1:upto]:
        q=p; pred=lambda t:q.at([t],False)[0,:3]; T=[]
        for b in ('earth','moon'):          # which world is it? Try both and keep the one the whole path agrees with
            E=[i for i in I if pointing(AT[i]['t'])[1]]; M=measure(E or I,b,pred)      # star-pointed photos first; they need no rough guess
            if not M: continue
            z=q.copy(); z.add(M); z.solve()
            for _ in range(2 if z.cost-q.cost<2000 else 0):                                                    # then every photo, oriented with the improved path
                w=z; M=measure(I,b,lambda t:w.at([t],False)[0,:3]); z=q.copy(); z.x0,z.dv=w.x0.copy(),[v.copy() for v in w.dv[:len(q.dv)]]; z.add(M); z.dv[-1]=w.dv[-1].copy(); z.solve()
            log('') if 0 else None
            log(f"  {R_(I[0])} if {b}: {M[0]['d']:.0f} km away, misfit {z.cost-q.cost:.0f}"); T.append((z.cost,z))
        p=min(T,key=lambda v:v[0])[1]; hist.append(p)
    return hist
from stars import R as _R
def R_(i): return _R[i]['utc'].strip()[5:16]
if __name__=='__main__':
    import time; t=time.time(); H=run(upto=int(sys.argv[1]) if len(sys.argv)>1 else None)
    for p in H:
        T=p.S[-1][-1]['t']; X,V=p.at([T]); print(R_(p.S[-1][-1]['i']),p.S[-1][0]['b'],'photos',len(p.S[-1]),'stars',sum(m['star'] for m in p.S[-1]),'1-sigma km',np.sqrt(np.linalg.eigvalsh(V[0])).round(1),'misfit per number',round(p.cost/p.nres,2),'bias',p.bias.round(2).tolist()[-1],'push m/s',[(v*1e3).round(2).tolist() for v in p.dv][-1:])
    print(round(time.time()-t),'s')
    import pickle; pickle.dump(H,open('scratch/hist.pkl','wb'))
