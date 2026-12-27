"""Finds the sunlit edge of the Earth or Moon to a fraction of a pixel in every short exposure, and fits a round outline."""
import numpy as np, json
from multiprocessing import Pool
from scipy.optimize import least_squares
from stars import *; from calibrate import project,unproject
P=np.array(json.load(open('data/camera.json'))['p'])
def cone(xy,w=None):
    u=unproject(P,xy); c=np.linalg.lstsq(u,np.ones(len(u)),rcond=None)[0]; n=np.linalg.norm(c); a0=np.arccos(np.clip(1/n,-1,1)) if n>1 else .01; c=c/n
    b1=np.cross(c,[0,1,0]); b1/=np.linalg.norm(b1); b2=np.cross(c,b1)
    def f(q): d=c+q[0]*b1+q[1]*b2; d/=np.linalg.norm(d); return (np.arctan2(np.linalg.norm(np.cross(u,d),axis=1),u@d)-q[2])*P[0]
    r=least_squares(f,[0,0,a0],loss='soft_l1',f_scale=.4,x_scale=[1e-4]*3); d=c+r.x[0]*b1+r.x[1]*b2; return d/np.linalg.norm(d),r.x[2],f(r.x)
def outline(c,rho,phi):
    b1=np.cross(c,[0,1,0]); b1/=np.linalg.norm(b1); b2=np.cross(c,b1)
    return project(P,np.cos(rho)*c+np.sin(rho)*(np.cos(phi)[:,None]*b1+np.sin(phi)[:,None]*b2))
def one(i):
    im=load(i); im=nd.median_filter(im,3) if 0 else im
    s=nd.uniform_filter(im,5); lit=s>max(25,.15*np.percentile(s,99.9)); lab,n=nd.label(lit[::2,::2]); 
    if n==0: return dict(i=i,ok=False)
    z=np.bincount(lab.ravel())[1:]; k=z.argmax()+1; ys,xs=np.nonzero(lab==k); ys,xs=ys*2.,xs*2.
    if len(ys)<800: return dict(i=i,ok=False)
    # rough circle: hull points, then the largest-support circle through random triples
    from scipy.spatial import ConvexHull
    h=np.column_stack([xs,ys]); h=h[ConvexHull(h).vertices]; seg=[]
    for a,b in zip(h,np.roll(h,-1,0)):
        if np.hypot(*(b-a))<40: seg.append((a+b)/2)
    seg=np.array(seg) if len(seg)>8 else h; g=np.random.default_rng(i); best=(-1,)
    for _ in range(600):
        a,b,c=seg[g.choice(len(seg),3,replace=False)]; D=2*(a[0]*(b[1]-c[1])+b[0]*(c[1]-a[1])+c[0]*(a[1]-b[1]))
        if abs(D)<50: continue
        ux=((a@a)*(b[1]-c[1])+(b@b)*(c[1]-a[1])+(c@c)*(a[1]-b[1]))/D; uy=((a@a)*(c[0]-b[0])+(b@b)*(a[0]-c[0])+(c@c)*(b[0]-a[0]))/D; r=np.hypot(a[0]-ux,a[1]-uy)
        if r>1500: continue
        m=(np.abs(np.hypot(seg[:,0]-ux,seg[:,1]-uy)-r)<3).sum()
        if m>best[0]: best=(m,ux,uy,r)
    _,cx,cy,r=best; ph=np.arange(0,2*np.pi,np.pi/720); base=np.column_stack([cx+r*np.cos(ph),cy+r*np.sin(ph)]); S=nd.gaussian_filter(im,.6)
    for it in range(3):
        nrm=np.column_stack([np.cos(ph),np.sin(ph)]); off=np.arange(-22,14.01,.25); X=base[:,None,0]+off*nrm[:,None,0]; Y=base[:,None,1]+off*nrm[:,None,1]; pr=nd.map_coordinates(S,[Y,X],order=1,mode='nearest')
        pr=(pr+np.roll(pr,1,0)+np.roll(pr,-1,0))/3; e=np.zeros(len(ph))
        dv=np.diff(nd.gaussian_filter1d(pr,4,axis=1),axis=1); e=off[dv.argmin(1)]
        for _ in range(4):
            ins=np.array([p[(off>x-6)&(off<x-2.5)].mean() if x>-15 else 0 for p,x in zip(pr,e)]); out=np.array([p[(off>x+4)&(off<x+10)].mean() if x<8 else 1e3 for p,x in zip(pr,e)]); hf=(ins+out)/2
            ab=pr>hf[:,None]; last=len(off)-1-ab[:,::-1].argmax(1); last=np.clip(last,0,len(off)-2); y0=pr[np.arange(len(ph)),last]; y1=pr[np.arange(len(ph)),last+1]; e=off[last]+.25*np.clip((y0-hf)/np.maximum(y0-y1,1e-6),0,1)
        good=(ins-out>30)&(e>-14)&(e<7); pts=base+e[:,None]*nrm
        if good.sum()<60: return dict(i=i,ok=False)
        c,rho,res=cone(pts[good])
        k=np.abs(res)<max(1.5,3*np.median(np.abs(res)))
        if k.sum()<60: return dict(i=i,ok=False)
        c,rho,res=cone(pts[good][k]); o=outline(c,rho,ph); cen=o.mean(0); ang=np.arctan2(o[:,1]-cen[1],o[:,0]-cen[0]); oo=np.argsort(ang); ang,o=ang[oo],o[oo]; ph=ang; base=o
    xy=pts[good][k]; tot=im-2; tot[tot<15]=0; yy,xx=np.mgrid[:2048,:2592]; w=(np.hypot(xx-cen[0],yy-cen[1])<rho*P[0]*1.05)*tot; lx,ly=(w*xx).sum()/w.sum()-cen[0],(w*yy).sum()/w.sum()-cen[1]
    return dict(i=i,ok=True,c=c.tolist(),rho=float(rho),rpx=float(rho*P[0]),rms=float(np.sqrt((res**2).mean())),arc=float(good.sum()/4),n=len(xy),xy=np.round(xy,3).tolist(),ins=np.round(ins[good][k]).astype(int).tolist(),light=[float(lx),float(ly)],cen=cen.tolist(),peak=float(np.percentile(im[lit],99)))
if __name__=='__main__':
    A=json.load(open('data/attitude.json')); D=[r['i'] for r in A if r['kind']=='disk']
    with Pool(3) as p: o=p.map(one,D,chunksize=4)
    json.dump(o,open('data/limb.json','w'))
    for r in o[::6]: print(r['i'],R[r['i']]['utc'][5:19],r['ok'] and [round(r['rpx'],2),np.round(r['cen'],1).tolist(),round(r['rms'],2),r['arc'],r['n'],np.round(np.degrees(np.arctan2(r['light'][1],r['light'][0]))),round(r['peak'])])
    print('failed',[r['i'] for r in o if not r['ok']])
