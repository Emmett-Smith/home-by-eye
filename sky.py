"""Where the Moon, Earth and Sun are (JPL tables), and the shape of the two worlds."""
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from datetime import datetime
C=299792.458; GM=dict(earth=398600.4418,moon=4902.800066,sun=132712440041.9)
def _t(n):
    T=[];X=[];o=0
    for l in open(f'data/eph_{n}.txt'):
        if '$$EOE' in l: break
        if o: q=l.split(','); T.append((float(q[0])-2440587.5)*86400-69.184); X.append([float(x) for x in q[2:8]])  # TDB to UTC
        if '$$SOE' in l: o=1
    X=np.array(X); return CubicHermiteSpline(T,X[:,:3],X[:,3:])
_m,_e,_s=_t(301),_t(399),_t(10)
def moon(t): return _m(t)-_e(t)            # from Earth's centre, km, J2000 axes
def sun(t): return _s(t)-_e(t)
def body(b,t): return moon(t) if b=='moon' else np.zeros(3) if np.ndim(t)==0 else np.zeros((len(t),3))
VE=_e.derivative()(datetime(2026,4,5,12).timestamp()-0) # rough: only used for the 20 arcsecond aberration shift
def seen(u): u=u+VE/C; return u/np.linalg.norm(u,axis=-1,keepdims=True)      # true direction -> where it appears
def true(u): u=u-VE/C; return u/np.linalg.norm(u,axis=-1,keepdims=True)

def _pole(year=2026.27): T=(year-2000)/100; z=np.radians(.5567*T); return np.array([-np.sin(z),0,np.cos(z)])
def shape(b,air=0.):
    """Matrix A with x'Ax=1 on the surface. Earth is flattened; `air` lifts its visible edge."""
    if b=='moon': return np.eye(3)/1737.4**2
    p=_pole(); a,c=6378.137+air,6356.752+air; return np.eye(3)/a**2+np.outer(p,p)*(1/c**2-1/a**2)
