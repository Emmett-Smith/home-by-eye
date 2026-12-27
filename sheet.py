"""Contact sheet of raw photos, brightness stretched, to see what each one holds."""
import sys, csv, numpy as np
from PIL import Image, ImageDraw
a,b,step=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); R=list(csv.DictReader(open('data/photos.csv')))[a:b:step]
W=324;H=256;n=len(R);c=5;S=Image.new('L',(c*W,((n+c-1)//c)*(H+14)));d=ImageDraw.Draw(S)
for i,r in enumerate(R):
    f='data/raw/'+r['url'].strip().split('/')[-1]
    try: im=np.array(Image.open(f)).astype(float)
    except Exception as e: print(f,e); continue
    if im.ndim>2: im=im[...,0]
    q=np.percentile(im,[1,50,99.9]); s=im.reshape(256,8,324,8).max((1,3)); x,y=(i%c)*W,(i//c)*(H+14)
    S.paste(Image.fromarray(np.clip((s-q[0])/(max(q[2]-q[0],8))*255,0,255).astype('uint8')),(x,y+14)); d.text((x,y),f"{a+i*step} {r['utc'][8:19]} {q[1]:.0f}/{im.max():.0f}/{(im>250).sum()}",fill=255)
S.save(sys.argv[4])
