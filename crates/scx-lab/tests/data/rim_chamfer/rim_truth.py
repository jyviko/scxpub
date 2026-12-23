#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""PF7083. The truth (ruling D59) of an equal chamfer d on the rim of a hole of radius 5 about
(hx, 25) through the block 50 x 50 x 10 whose top edge x = 0 is rounded 10 (the case lab's
hole_rim_over_round).

At each rim point, in the rim's normal plane: the wall's section d down and the top's section d
out (over the round where x < 10), each marched by RK4, and the chord between the feet. The
polygon's area times 1 - q.K (q its centroid from the rim, K the rim's curvature vector) is
integrated over the rim, by Gauss split where the rim or the top's foot crosses x = 10, with
Richardson in the march's step. Written apart from scx-blend tests/rim_tangent_chamfer.rs's
integrator. Checked at hx 30 (all on the plane) against the cone's pi (5 + d / 3) d^2.

usage: rim_truth.py     (needs numpy; prints hx, d, the volume at 8 and 16 Gauss pieces)"""
import numpy as np
from numpy.polynomial.legendre import leggauss
R=10.;r=5.
def rim(t,hx):
    c,s=np.cos(t),np.sin(t); x=hx+r*c; dx=-r*s; ddx=-r*c
    u=np.minimum(x-10,0.); z=np.sqrt(R*R-u*u)
    on=x<10
    z1=np.where(on,-u*dx/z,0); z2=np.where(on,(-(dx*dx+u*ddx)-z1*z1)/z,0)
    P=np.stack([x,25+r*s,z],-1); D=np.stack([dx,r*c,z1],-1); E=np.stack([ddx,-r*s,z2],-1)
    sp=np.linalg.norm(D,axis=-1,keepdims=True); T=D/sp
    K=(E-(E*T).sum(-1,keepdims=True)*T)/sp**2
    return P,T,K,sp[...,0]
def ntop(p):
    n=np.stack([np.minimum(p[...,0]-10,0),0*p[...,0],np.where(p[...,0]<10,p[...,2],1.)],-1)
    return n/np.linalg.norm(n,axis=-1,keepdims=True)
def march(P,T,nf,d,n,ref):
    def dirn(p):
        v=np.cross(nf(p),T); return v/np.linalg.norm(v,axis=-1,keepdims=True)
    s=np.sign((dirn(P)*ref).sum(-1,keepdims=True)); h=d/n; out=[P]; p=P
    f=lambda q:s*dirn(q)
    for _ in range(n):
        k1=f(p);k2=f(p+h/2*k1);k3=f(p+h/2*k2);k4=f(p+h*k3)
        p=p+h/6*(k1+2*k2+2*k3+k4); out.append(p)
    return np.stack(out)
def removed(hx,d,n,G=16,sub=8):
    def nwall(p):
        v=np.stack([p[...,0]-hx,p[...,1]-25,0*p[...,0]],-1); return v/np.linalg.norm(v,axis=-1,keepdims=True)
    ks=[0.,np.pi]
    if abs(10-hx)<r: ks.append(np.arccos((10-hx)/r))
    # where the top's foot (radial in the flat, length d) reaches x=10
    for k in [(10-hx)/(r+d)]:
        if -1<k<1: ks.append(np.arccos(k))
    ks=sorted(ks); x,w=leggauss(G); tot=0
    for a,b in zip(ks,ks[1:]):
        # cluster by a smooth map near both ends
        e=np.linspace(a,b,sub+1)
        t=np.concatenate([(p+q)/2+(q-p)/2*x for p,q in zip(e,e[1:])]); W=np.concatenate([(q-p)/2*w for p,q in zip(e,e[1:])])
        P,T,K,sp=rim(t,hx)
        out=np.stack([np.cos(t),np.sin(t),0*t],-1)
        A=march(P,T,ntop,d,n,out); B=march(P,T,nwall,d,n,np.broadcast_to([0,0,-1.],P.shape))
        poly=np.concatenate([A,B[:0:-1]])-P   # P..footA, footB..toward P
        q=poly; qn=np.roll(poly,-1,0)
        c=(np.cross(q,qn)*T).sum(-1); area=c.sum(0)/2
        cen=((q+qn)*c[...,None]).sum(0)/6
        sg=np.sign(area); dA=sg*(area-(cen*K).sum(-1))
        tot+=(W*sp*dA).sum()
    return 2*tot
def base(hx):
    x,w=leggauss(200); g=0
    cut=np.arccos(np.clip((10-hx)/r,-1,1)); 
    for a,b in [(0,cut),(cut,np.pi)]:   # x=hx+r cos t, strip 2 r sin t
        t=(a+b)/2+(b-a)/2*x; X=hx+r*np.cos(t); u=np.minimum(X-10,0)
        g+=((b-a)/2*w*2*r*np.sin(t)*r*np.sin(t)*np.sqrt(R*R-u*u)).sum()
    return 25000-(100-25*np.pi)*50-g
for hx,d in [(10,8),(10,4),(12,8.1),(12,4),(11,8.1),(13,8.1),(14,8.1),(30,8)]:
    v=[removed(hx,d,n) for n in (100,200)]
    f=removed(hx,d,200,16,16)
    a=base(hx)-(4*v[1]-v[0])/3
    print(hx,d,'%.7f %.7f'%(a,a-(f-v[1])),'cone %.7f'%(base(30)-np.pi*(5+d/3)*d*d) if hx==30 else '')
