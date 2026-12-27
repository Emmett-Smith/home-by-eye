"""Radio frequency record from the Dwingeloo telescope (CAMRAS, CC BY 4.0) and what a given path predicts for it."""
import numpy as np, glob
from datetime import datetime, timedelta, timezone
import sky
C=sky.C
SITE=dict(DWINGELOO=(52.8120,6.3961,.070),DSN_56=(40.4260,-4.2512,.835),DSN_54=(40.4256,-4.2541,.837),DSN_55=(40.4243,-4.2526,.819),DSN_53=(40.4274,-4.2497,.826),DSN_63=(40.4314,-4.2480,.865),DSN_65=(40.4272,-4.2507,.834),
 DSN_24=(35.3399,-116.8748,.951),DSN_25=(35.3376,-116.8754,.960),DSN_26=(35.3357,-116.8730,.969),DSN_14=(35.4259,-116.8895,1.001),DSN_34=(-35.3985,148.9820,.692),DSN_35=(-35.3958,148.9815,.695),DSN_36=(-35.3951,148.9785,.685),DSN_43=(-35.4024,148.9813,.689))
def ecef(s):
    la,lo,h=SITE[s]; la,lo=np.radians([la,lo]); e2=.00669438; n=6378.137/np.sqrt(1-e2*np.sin(la)**2); return np.array([(n+h)*np.cos(la)*np.cos(lo),(n+h)*np.cos(la)*np.sin(lo),(n*(1-e2)+h)*np.sin(la)])
def _prec(year=2026.27):
    T=(year-2000)/100; z,t,x=[np.radians(v*T/3600) for v in (2306.2181,2004.3109,2306.2181)]; R3=lambda a:np.array([[np.cos(a),np.sin(a),0],[-np.sin(a),np.cos(a),0],[0,0,1]]); R2=lambda a:np.array([[np.cos(a),0,-np.sin(a)],[0,1,0],[np.sin(a),0,np.cos(a)]]); return R3(-z)@R2(t)@R3(-x)
_P=_prec().T
def station(s,t):
    """Position of a ground station in J2000 axes, km from Earth's centre, at many times."""
    t=np.asarray(t,float); d=t/86400+2440587.5-2451545; T=d/36525; g=np.radians((280.46061837+360.98564736629*d+.000387933*T*T)%360); x,y,z=ecef(s); return np.stack([x*np.cos(g)-y*np.sin(g),x*np.sin(g)+y*np.cos(g),np.full(t.shape,z)],-1)@_P.T
def load():
    out=[]
    for f in sorted(glob.glob('data/radio/*.tdm')):
        m={};D=[]
        for l in open(f):
            l=l.strip()
            if l.startswith('META_START'): m={};D=[]
            elif l.startswith('DATA_STOP'):
                if D: out.append(dict(m,f=f[-12:-4],t=np.array([d[0] for d in D]),hz=np.array([d[1] for d in D])))
            elif l.startswith('RECEIVE_FREQ'): a,b=l.split('=')[1].split(); D.append((datetime.strptime(a[:8]+a[8:17],'%Y-%jT%H:%M:%S').replace(tzinfo=timezone.utc).timestamp()+float('0'+a[a.index('.'):]) if '.' in a else 0,float(b)))
            elif '=' in l and not D: k,v=l.split('=',1); m[k.strip()]=v.strip()
        if D and (not out or out[-1]['t'][0]!=D[0][0]): out.append(dict(m,f=f[-12:-4],t=np.array([d[0] for d in D]),hz=np.array([d[1] for d in D])))
    return out
def legs(path,t,up):
    """Total light path (km), station -> capsule -> telescope, for reception times t. path(t): capsule position."""
    rx=station('DWINGELOO',t); tau=np.full(len(t),1.)
    for _ in range(3): x=path(t-tau); d=np.linalg.norm(x-rx,axis=1); tau=d/C
    tb=t-tau
    if up is None: return d
    u=tau*1.
    for _ in range(3): q=station(up,tb-u); e=np.linalg.norm(x-q,axis=1); u=e/C
    return d+e
def shift(path,t,up): return -(legs(path,t+.5,up)-legs(path,t-.5,up))/C     # fractional pitch shift over the one second count
