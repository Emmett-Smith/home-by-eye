"""Finds stars in a raw photo: smooth background removed, hot pixels rejected, centre to a fraction of a pixel."""
import numpy as np, csv
from PIL import Image
from scipy import ndimage as nd
R=list(csv.DictReader(open('data/photos.csv')))
def load(i): return np.array(Image.open('data/raw/'+R[i]['url'].strip().split('/')[-1])).astype(np.float32)
def spots(im,hot=None,k=6,mask=None):
    im=im.copy()
    if hot is not None: im[hot]=np.nan; m=nd.generic_filter if 0 else None; g=nd.uniform_filter(np.nan_to_num(im),3); w=nd.uniform_filter((~hot).astype(np.float32),3); im=np.where(hot,g/np.maximum(w,1e-3),im)
    bg=nd.uniform_filter(nd.median_filter(im[::4,::4],9).repeat(4,0).repeat(4,1),17)
    d=im-bg; s=nd.gaussian_filter(d,1.2); v=s[::3,::3]; sg=1.4826*np.median(np.abs(v-np.median(v)))
    pk=(s==nd.maximum_filter(s,9))&(s>k*sg)
    if mask is not None: pk&=~mask
    o=[]
    for y,x in zip(*np.nonzero(pk)):
        if y<6 or x<6 or y>im.shape[0]-7 or x>im.shape[1]-7: continue
        cy,cx=float(y),float(x); Y,X=np.mgrid[y-5:y+6,x-5:x+6]; p=d[y-5:y+6,x-5:x+6]
        for _ in range(12):
            w=np.exp(-((Y-cy)**2+(X-cx)**2)/(2*1.8**2)); f=(w*p).sum()
            if f<=0: break
            ny,nx=(w*p*Y).sum()/f,(w*p*X).sum()/f; dy,dx=ny-cy,nx-cx; cy+=1.6*dy; cx+=1.6*dx
            if abs(dy)+abs(dx)<1e-3: break
        if abs(cy-y)>2 or abs(cx-x)>2: continue
        q=np.clip(p,0,None); sharp=p[5,5]/max(q[3:8,3:8].sum(),1)
        o.append((cx,cy,float(w.ravel()@p.ravel()),float(s[y,x]/sg),float(sharp)))
    return np.array(sorted(o,key=lambda t:-t[2])) if o else np.zeros((0,5))
