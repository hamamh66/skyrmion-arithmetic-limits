"""Optical skyrmion readout and local degree tests. H. Hamam, MIT."""
import numpy as np
import csv
from pathlib import Path
def stokes(a,b):
    d=abs(a)**2+abs(b)**2
    assert d.min()>1.e-18
    c=2*a.conj()*b/d
    return np.stack([c.real,c.imag,(abs(a)**2-abs(b)**2)/d],-1)

def degree(s,p):
    # Oriented preimages in a spherical triangulation of the disc
    p=np.array(p)/np.linalg.norm(p)
    a,b=s[:-1],s[1:]
    c,d=np.roll(b,-1,1),np.roll(a,-1,1)
    count=0
    for u,v,w in [(a,b,c),(a,c,d)]:
        uv=np.cross(u,v)
        sign=np.sign((uv*w).sum(-1))
        inside=(sign*(uv@p)>0)&(sign*(np.cross(v,w)@p)>0)&(sign*(np.cross(w,u)@p)>0)
        count+=int(sign[inside].sum())
    return count

def save(name,header,rows):
    with Path(name+'.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)

def grid(L):
    r=np.linspace(0,1,L+1)[:,None]
    t=np.arange(2*L)*np.pi/L
    return r,t,r*np.exp(1j*t)

def run():
    N,S=[.011,.017,1],[.013,-.011,-1]
    rng=np.random.default_rng(20261222)
    r,t,z=grid(48)
    e=1-r*r
    rows=[]
    for i in range(1000):
        # unitary array [[a,-b*],[b,a*]], normalized by the column norm
        h=i%5-2
        w=(z if h>=0 else z.conj())**abs(h)
        x,y,u,v=rng.uniform(-.7,.7,4)
        a=w*np.exp(1j*e*(x*z.real+y*z.imag))
        b=e*np.exp(1j*(u*z.real+v*z.imag))
        norm=np.sqrt(abs(a)**2+abs(b)**2)
        a,b=a/norm,b/norm
        counts=[]
        for n in [-1,0,1]:
            f=(z if n>=0 else z.conj())**abs(n)
            g=e
            counts.append(degree(stokes(a*f-b.conj()*g,b*f+a.conj()*g),[.41,.37,-.85]))
        rows.append([i,h,x,y,u,v,*counts])
    save('arrays','trial h x y u v n_minus1 n_zero n_plus1',rows)
    print('Arrays with all three offsets correct:',sum(q[-3:]==[q[1]-1,q[1],q[1]+1] for q in rows))
    rows=[]
    trials=0
    while len(rows)<1000:
        trials+=1
        co=rng.normal(size=(2,3))+1j*rng.normal(size=(2,3))
        a,b=[c[0]+c[1]*z+c[2]*z.conj() for c in co]
        norm=np.sqrt(abs(a)**2+abs(b)**2)
        if norm.min()<.12*norm.max() or min((abs(k[-1])/norm[-1]).min() for k in (a,b))<.20: continue
        s=stokes(a,b)
        rows.append([trials,degree(s,N),degree(s,S),degree(stokes(a,e*b),S),degree(stokes(e*a,b),N),*co.ravel()])
    save('filters','draw QN QS DN DS a0 az abar b0 bz bbar',rows)
    print('Filter draws, unequal regions, both selections correct:',trials,sum(q[1]!=q[2] for q in rows),sum(q[1]==q[4] and q[2]==q[3] for q in rows))
    checks=[]
    for L in [24,48,96,192]:
        r,t,z=grid(L)
        for k in range(1,7):
            for m in (1,3,8):
                for d in (0,.3,.8):
                    b=z**k*np.exp(1j*d*r**m*np.sin(m*t))
                    a=np.ones_like(z)
                    e=1-r*r
                    checks.append([L,k,m,d,degree(stokes(a,e*b),S),degree(stokes(e*a,b),N)])
    save('mesh','L k harmonic amplitude DN DS',checks)
    print('Meron checks passed by mesh:',[sum(q[-2:]==[0,q[1]] for q in checks if q[0]==L) for L in [24,48,96,192]])
    save('extinction','dB delta area_N area_S',[[j,10**(-j/20),1/(1+10**(j/10)),1-1/(1+10**(j/10))] for j in range(10,61)])
    # Equator, identity versus k-fold azimuth map. Refine the sample maximum.
    errors=[]
    for k in range(2,7):
        lo,hi=0.,2*np.pi
        for step in range(6):
            t=np.linspace(lo,hi,66)
            err=np.arccos(np.clip(np.cos((k-1)*t),-1,1))
            j=err.argmax()
            errors.append([k,step,t[j],np.degrees(err[j])])
            lo,hi=t[j-1],t[j+1]
    save('angles','k refinement theta_rad error_deg',errors)
    print('Final angular maxima in degrees:',[round(float(q[3]),6) for q in errors if q[1]==5])
if __name__=='__main__':
    run()
