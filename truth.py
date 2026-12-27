"""NASA's reconstructed path. Refuses the test dates (April 4 on) unless FROZEN exists, which is made when the method is locked."""
import numpy as np, os
from datetime import datetime
from scipy.interpolate import CubicHermiteSpline
LOCK=datetime(2026,4,4).timestamp()
def load(final=False):
    if final and not os.path.exists('FROZEN'): raise SystemExit('Method is not frozen yet: test dates stay closed.')
    seg=[];cur=None
    for l in open('data/nasa_path.oem'):
        if l.startswith('META_STOP'): cur=[]; seg.append(cur)
        elif l.startswith('META_START') or l.startswith('COVARIANCE'): cur=None
        elif cur is not None and l[:4]=='2026':
            q=l.split(); t=datetime.fromisoformat(q[0]+'+00:00').timestamp()
            if final or t<datetime.fromisoformat('2026-04-04T00:00:00+00:00').timestamp(): cur.append([t]+[float(x) for x in q[1:7]])
    S=[np.array(s) for s in seg if len(s)>3]; return [(s[0,0],s[-1,0],CubicHermiteSpline(s[:,0],s[:,1:4],s[:,4:7])) for s in S]
def at(t,S):
    for a,b,f in S:
        if a<=t<=b: return f(t)
    for a,b,f in S:                      # NASA's file has gaps of a few seconds between pieces
        if a-40<=t<=b+40: return f(t)
    raise ValueError('no truth at that time')
