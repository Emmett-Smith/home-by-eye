"""Star directions for April 2026 from the HYG catalogue (Hipparcos positions carried forward by their own motion)."""
import numpy as np, csv
def load(maxmag=7.5,year=2026.26):
    v=[];m=[];n=[]
    for r in csv.DictReader(open('data/hip.csv')):
        if r['proper']=='Sol' or not r['mag'] or float(r['mag'])>maxmag: continue
        a,d=np.radians(float(r['ra'])*15),np.radians(float(r['dec'])); t=year-2000; k=np.radians(1/3.6e6)*t
        d2=d+float(r['pmdec'] or 0)*k; a2=a+float(r['pmra'] or 0)*k/np.cos(d)
        v.append((np.cos(d2)*np.cos(a2),np.cos(d2)*np.sin(a2),np.sin(d2))); m.append(float(r['mag'])); n.append(r['proper'] or (r['bayer']+' '+r['con']).strip() or 'HIP '+r['hip'])
    o=np.argsort(m); return np.array(v)[o],np.array(m)[o],np.array(n)[o]
