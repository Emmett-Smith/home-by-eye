"""Run: python -m unittest discover -s tests   (from the project folder; the first three need no photos)"""
import sys, os, json, unittest, numpy as np
sys.path.insert(0,'.')
from scipy.spatial.transform import Rotation as Ro
import sky, solve, truth
from calibrate import project, unproject
P=np.array(json.load(open('data/camera.json'))['p'])
class T(unittest.TestCase):
    def test_lens_round_trip(s):
        xy=np.random.default_rng(0).uniform([0,0],[2592,2048],(200,2)); s.assertLess(np.abs(project(P,unproject(P,xy))-xy).max(),1e-3)
    def test_blind_star_solver(s):
        g=np.random.default_rng(3); hit=0
        for _ in range(20):
            Q=Ro.random(random_state=int(g.integers(1e6))); c=Q.apply(solve.V[solve.M<6]); a=c[c[:,2]>.9]; xy=np.column_stack([a[:,0]/a[:,2]*P[0]+solve.C[0],a[:,1]/a[:,2]*P[0]+solve.C[1]]); m=(xy>0).all(1)&(xy[:,0]<2592)&(xy[:,1]<2048); xy=xy[m][:30]+g.normal(0,.2,(min(30,m.sum()),2))
            n,R=solve.lost(xy,P[0],tol=.0008,nb_im=12,nv=30,need=12,px=4); hit+=R is not None and (Ro.from_matrix(R)*Q.inv()).magnitude()<2e-3   # rough answer from two stars; refining comes after
        s.assertGreaterEqual(hit,18)
    def test_gravity_matches_nasa_on_practice_day(s):
        import filter as F
        S=truth.load(); a=1775180000.; b=a+15*3600; v=lambda t:(truth.at(t+5,S)-truth.at(t-5,S))/10; p=F.Path(np.r_[truth.at(a,S),v(a)],a); e=np.linalg.norm(p.at([b],False)[0,:3]-truth.at(b,S)) ; s.assertLess(e,40)
    def test_position_from_a_made_up_photo(s):
        import fix
        i=203; t=fix.AT[i]['t']; X=np.array([-9e4,-1.4e5,-8e4]); Q=fix.sun_pointing.__globals__['Ro'].align_vectors([[0,0,1.]],[-X/np.linalg.norm(X)])[0]; A=sky.shape('earth',0); d=np.linalg.norm(X); th=np.linspace(0,2*np.pi,400); w=-X/d; e1=np.cross(w,[0,0,1.]); e1/=np.linalg.norm(e1); e2=np.cross(w,e1); out=[]
        for q in th:   # find each edge direction of the flattened Earth by bisection
            lo,hi=.02,.06
            for _ in range(50):
                m=(lo+hi)/2; r=np.cos(m)*w+np.sin(m)*(np.cos(q)*e1+np.sin(q)*e2); D=(r@A@X)**2-(X@A@X-1)*(r@A@r); lo,hi=(m,hi) if D>0 else (lo,m)
            out.append(r)
        old=fix.LI[i]; from limb import cone
        xy=project(P,Q.apply(sky.seen(np.array(out)))); c,rho,_=cone(xy); fix.LI[i]=dict(old,xy=xy.tolist(),c=c.tolist(),rho=rho); r=fix.locate(i,'earth',Q,0,16); fix.LI[i]=old; s.assertLess(np.linalg.norm(r['X']-X),2)
    def test_page_shows_the_locked_scores(s):
        d=json.loads(open('web/data.js').read()[9:]); k=json.load(open('data/score.json')); s.assertEqual([round(f['miss']) for f in d['score']['filter']],[round(f['miss']) for f in k['filter']]); s.assertTrue(all(f['inside'] for f in k['filter']))
unittest.main(argv=['x','-v']) if __name__=='__main__' else None
