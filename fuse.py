"""Photos plus one volunteer radio telescope: the same path filter, now also hearing the capsule's pitch."""
import numpy as np, pickle, sys, json
from filter import *; import radio
SH=1.5; STEP=600; F0=2216.5e6     # allowed error of each radio reading (Hz), one reading kept every ten minutes, carrier
def blocks(H,use=('photo','radio')):
    """Everything observed, in time order. Photos are re-used exactly as the photo-only filter measured them."""
    B=[]
    if 'photo' in use: B+=[dict(kind='photo',a=p.S[-1][0]['t'],b=p.S[-1][-1]['t'],M=p.S[-1]) for p in H]
    if 'radio' in use:
        for s in radio.load():
            if s.get('PARTICIPANT_1')=='ORION' or s['t'][0]<1775174400: continue      # skip free-running transmitter, and April 2 before the burn
            q=np.arange(s['t'][0]+30,s['t'][-1]-30,STEP); t=[];h=[]
            for c in q:      # each reading: middle value of a minute, after removing its slope
                k=np.abs(s['t']-c)<30
                if k.sum()>30: g=np.polyfit(s['t'][k]-c,s['hz'][k],1); r=s['hz'][k]-np.polyval(g,s['t'][k]-c); w=np.abs(r)<4*np.median(np.abs(r))+.05; t.append(c); h.append(np.polyfit(s['t'][k][w]-c,s['hz'][k][w],1)[1])
            if len(t)>=3: t,h=np.array(t),np.array(h); B.append(dict(kind='radio',a=t[0],b=t[-1],t=t,hz=h,rx=radio.station('DWINGELOO',t),vrx=(radio.station('DWINGELOO',t+1)-radio.station('DWINGELOO',t-1))/2))
    return sorted(B,key=lambda b:b['b'])
class Fused(Path):
    def solve(s,B,iters=40):
        """One push of about 1 m/s allowed in every quiet gap of over two hours."""
        s.S=[[dict(t=max(b['b'] for b in B))]]; ev=sorted((b['a'],b['b']) for b in B); kg=[]; e=ev[0][1]
        for a,b in ev[1:]:
            if a-e>7200: kg.append(grid((a+e)/2))
            e=max(e,b)
        old=dict(zip(s.kg,s.dv)); s.kg=kg; s.dv=[old.get(k,np.zeros(3)) for k in kg]; n=len(kg); K=6+3*n; nb=sum(3 if b['kind']=='photo' else 1 for b in B); bias=np.zeros(nb); last=1e99
        for b in B:
            if b['kind']=='radio' and 'tau' not in b: b['tau']=np.full(len(b['t']),1.)
        for it in range(iters):
            ts=np.concatenate([[m['t'] for m in b['M']] if b['kind']=='photo' else b['t']-b['tau'] for b in B]); X,J=s.spread(ts); R=[];H=[];c=0;o=K
            for b in B:
                if b['kind']=='photo':
                    for m in b['M']:
                        Y=X[c,:3]-sky.body(m['b'],m['t']); d=np.linalg.norm(Y); w=Y/d; g=m['rpx']/m['d']/SF; h=np.zeros(K+nb); h[:K]=g*(w@J[c,:3]); h[o]=SB/SF; R.append((d-m['d'])*g+bias[o-K]*SB/SF); H.append(h)
                        if m['star']:
                            u=m['X']/m['d']; e1=np.cross(u,[0,0,1.]); e1/=np.linalg.norm(e1); e2=np.cross(u,e1); sg=np.hypot(.3,m['rate'])
                            for q,e in enumerate((e1,e2)): h=np.zeros(K+nb); h[:K]=(e-(e@w)*w)@J[c,:3]/d*P[0]/sg; h[o+1+q]=SD/sg; H.append(h); R.append(((w@e)*P[0]+bias[o+1+q-K]*SD)/sg)
                        c+=1
                    o+=3
                else:
                    r=[]
                    for k in range(len(b['t'])):
                        x,v=X[c,:3],X[c,3:]; Y=x-b['rx'][k]; d=np.linalg.norm(Y); w=Y/d; vr=v-b['vrx'][k]; sh=-(w@vr)/(sky.C+w@v); b['tau'][k]=d/sky.C; h=np.zeros(K+nb); g=F0/SH; h[:K]=-g/sky.C*(w@J[c,3:]+((vr-(w@vr)*w)/d)@J[c,:3]); h[o]=5000/SH; r.append(g*sh-(b['hz'][k]-F0)/SH+bias[o-K]*5000/SH); H.append(h); c+=1
                    b['res']=np.array(r)*SH; R+=r; o+=1
            s.nres=len(R)
            for k in range(3*n): h=np.zeros(K+nb); h[6+k]=1/SV; H.append(h); R.append(s.dv[k//3][k%3]/SV)
            for k in range(nb): h=np.zeros(K+nb); h[K+k]=1; H.append(h); R.append(bias[k])
            R,H=np.array(R),np.array(H); s.cost=float(R@R); sc=1/np.linalg.norm(H,axis=0); U,z,Vt=np.linalg.svd(H*sc,full_matrices=False); s.C=(Vt.T/z**2)@Vt*np.outer(sc,sc)
            if abs(last-s.cost)<1e-4*(1+s.cost): break
            last=s.cost; dx=-sc*(Vt.T@((U.T@R)/z)); s.x0=s.x0+dx[:6]; s.dv=[v+q for v,q in zip(s.dv,dx[6:K].reshape(-1,3))]; bias=bias+dx[K:]
        return s
def run(H,use=('photo','radio')):
    """Solve again after every session, using only what had been seen by then."""
    B=blocks(H,use); out=[]; p0=H[0]; z=Fused(p0.x0,0,p0.k0)
    for i,b in enumerate(B):
        have=B[:i+1]
        if not any(q['kind']=='photo' for q in have): continue      # the first photos give the starting point
        z=z.copy(); z.solve(have); out.append((b['kind'],b['b'],z)); print(R_t(b['b']),b['kind'],'expects',round(float(np.sqrt(np.trace(z.at([b['b']])[1][0]))),1),'km; misfit per number',round(z.cost/z.nres,2),'radio left over Hz',round(float(np.sqrt(np.mean(np.concatenate([q['res'] for q in have if q['kind']=='radio'] or [[0]])**2))),2),flush=True)
    return out
def R_t(t): return datetime.fromtimestamp(t,timezone.utc).strftime('%b %d %H:%M')
from datetime import datetime, timezone
Path.copy=lambda s:_copy(s)
def _copy(s): z=type(s)(s.x0,0,s.k0); z.S=list(s.S); z.dv=[v.copy() for v in s.dv]; z.kg=list(s.kg); return z
if __name__=='__main__':
    H=pickle.load(open('scratch/hist.pkl','rb')); O=run(H); pickle.dump(O,open('scratch/fused.pkl','wb'))
