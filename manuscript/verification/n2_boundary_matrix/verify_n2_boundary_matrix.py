#!/usr/bin/env python3
"""Independent N=2 boundary-matrix audit: four configurations, capacity, sector checks."""
import hashlib, json, math, platform, sys
from pathlib import Path
import numpy as np
import sympy as sp
P=Path(__file__).resolve().parent
IN=P/'inputs.json'; OUT=P/'results.json'
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def w(D):
    a,b,c=D
    return a/(a+b),b/(a+b),b/(b+c),c/(b+c)
def edge(s,e,l,D):
    k=np.sqrt(complex(s)/D); z=np.exp(-k*e); den=1-np.exp(-2*k*l)
    d=1-z*(1-np.exp(-2*k*(l-e)))/den
    q=np.exp(-k*(l-e))*(1-np.exp(-2*k*e))/den
    return d,q
def outer(s,e,l,D):
    k=np.sqrt(complex(s)/D); z=np.exp(-k*e)
    return 1-z*(1+np.exp(-2*k*(l-e)))/(1+np.exp(-2*k*l))
def generic(g,s,e,L,D):
    p1m,p1p,p2m,p2p=w(D); g1,g2=g
    if g1=='C': vl,vr,wl,wr='1-','1+',1.,1.
    else: vl=vr='1'; wl,wr=p1m,p1p
    if g2=='C': xl,xr,xwl,xwr='2-','2+',1.,1.
    else: xl=xr='2'; xwl,xwr=p2m,p2p
    vs=list(dict.fromkeys([vl,vr,xl,xr])); ix={v:i for i,v in enumerate(vs)}; M=np.zeros((len(vs),len(vs)),complex)
    M[ix[vl],ix[vl]]+=wl*outer(s,e,L[0],D[0]); d,q=edge(s,e,L[1],D[1]); i,j=ix[vr],ix[xl]
    M[i,i]+=wr*d; M[i,j]-=wr*q; M[j,j]+=xwl*d; M[j,i]-=xwl*q; M[ix[xr],ix[xr]]+=xwr*outer(s,e,L[2],D[2])
    return vs,M
def explicit(g,s,e,L,D):
    p1m,p1p,p2m,p2p=w(D); n1=outer(s,e,L[0],D[0]); n3=outer(s,e,L[2],D[2]); d,q=edge(s,e,L[1],D[1])
    if g=='CC': return ['1-','1+','2-','2+'],np.array([[n1,0,0,0],[0,d,-q,0],[0,-q,d,0],[0,0,0,n3]],complex)
    if g=='CO': return ['1-','1+','2'],np.array([[n1,0,0],[0,d,-q],[0,-p2m*q,p2m*d+p2p*n3]],complex)
    if g=='OC': return ['1','2-','2+'],np.array([[p1m*n1+p1p*d,-p1p*q,0],[-q,d,0],[0,0,n3]],complex)
    return ['1','2'],np.array([[p1m*n1+p1p*d,-p1p*q],[-p2m*q,p2m*d+p2p*n3]],complex)
def mu(g,D):
    p1m,p1p,p2m,p2p=w(D); return {'CC':[1,1,1,1],'CO':[1,p2m,1],'OC':[1,p1p,1],'OO':[p2m,p1p]}[g]
def LC(g,e,L,D):
    p1m,p1p,p2m,p2p=w(D); l=L[1]; A=(l-e)*(2*l-e); B=l*l-e*e; z=1/(6*D[1]*l)
    if g=='CC':
        G=np.array([[0,0,0,0],[0,1/l,-1/l,0],[0,-1/l,1/l,0],[0,0,0,0]],float); C=np.diag([(L[0]-e/2)/D[0],0,0,(L[2]-e/2)/D[2]]); C[1:3,1:3]+=z*np.array([[A,B],[B,A]])
    elif g=='CO':
        G=np.array([[0,0,0],[0,1/l,-1/l],[0,-p2m/l,p2m/l]],float); C=np.diag([(L[0]-e/2)/D[0],0,p2p*(L[2]-e/2)/D[2]]); C[1:3,1:3]+=z*np.array([[A,B],[p2m*B,p2m*A]])
    elif g=='OC':
        G=np.array([[p1p/l,-p1p/l,0],[-1/l,1/l,0],[0,0,0]],float); C=np.diag([p1m*(L[0]-e/2)/D[0],0,(L[2]-e/2)/D[2]]); C[:2,:2]+=z*np.array([[p1p*A,p1p*B],[B,A]])
    else:
        G=np.array([[p1p/l,-p1p/l],[-p2m/l,p2m/l]],float); C=np.diag([p1m*(L[0]-e/2)/D[0],p2p*(L[2]-e/2)/D[2]])+z*np.array([[p1p*A,p1p*B],[p2m*B,p2m*A]])
    return G,C
def symcheck():
    k,l,e=sp.symbols('k l e',positive=True)
    ex=[1-sp.sinh(k*(l-e))/sp.sinh(k*l),sp.sinh(k*e)/sp.sinh(k*l),1-sp.cosh(k*(l-e))/sp.cosh(k*l)]
    tar=[e*(l-e)*(2*l-e)/(6*l),-e*(l*l-e*e)/(6*l),e*(l-e/2)]
    return [sp.simplify(sp.series(x,k,0,4).removeO().expand().coeff(k,2)-y)==0 for x,y in zip(ex,tar)]
def main():
    cfg=json.loads(IN.read_text()); L=np.array(cfg['layer_widths'],float); D=np.array(cfg['diffusivities'],float); e0=float(cfg['epsilon']); gs=['CC','CO','OC','OO']; assert 0<e0<.5*min(L)
    me={}; se={}; le={}; ce={}
    for g in gs:
        err=0.
        for re,im in cfg['complex_frequency_samples']:
            s=complex(re,im); va,A=generic(g,s,e0,L,D); vb,B=explicit(g,s,e0,L,D)
            assert va==vb and np.isfinite(A).all() and np.isfinite(B).all(); err=max(err,float(np.max(np.abs(A-B))))
        me[g]=err; A,C=LC(g,0.,L,D); m=np.array(mu(g,D)); W=np.diag(np.sqrt(m)); Wi=np.diag(1/np.sqrt(m)); As=W@A@Wi; Cs=W@C@Wi
        se[g]=[float(np.max(np.abs(As-As.T))),float(np.max(np.abs(Cs-Cs.T)))]; le[g]=[float(x) for x in np.linalg.eigvalsh((As+As.T)/2)]; ce[g]=[float(x) for x in np.linalg.eigvalsh((Cs+Cs.T)/2)]
        assert err<1e-11 and max(se[g])<1e-12 and min(ce[g])>0 and min(le[g])>-1e-12
    lr={}; mince=float('inf')
    for g in gs:
        worst=0.
        for e in [1e-4,1e-3,min(.013,.1*min(L))]:
            A,C=LC(g,e,L,D); m=np.array(mu(g,D)); W=np.diag(np.sqrt(m)); Wi=np.diag(1/np.sqrt(m)); Cs=W@C@Wi; mince=min(mince,float(np.min(np.linalg.eigvalsh((Cs+Cs.T)/2))))
            for s in [1e-4+2e-5j,1e-3+2e-4j,1e-2+2e-3j]:
                _,M=generic(g,s,e,L,D); worst=max(worst,float(np.linalg.norm(M/e-A-s*C,np.inf)/abs(s)**2))
        lr[g]=worst
    theta=math.pi/4; ellmin=float(min(L)); Dmax=float(max(D)); args=[-3*math.pi/4,-math.pi/2,-math.pi/4,0,math.pi/4,math.pi/2,3*math.pi/4]; mags=[1e-6,1e-3,1.,1e2,1e4]; minsv=float('inf'); nsv=0
    for e in sorted(set([1e-4,1e-3,e0,.25*ellmin,.49*ellmin])):
        for r in mags:
            for a in args:
                s=r*complex(math.cos(a),math.sin(a))
                for g in gs:
                    _,M=generic(g,s,e,L,D); sv=float(np.linalg.svd(M,compute_uv=False)[-1]); minsv=min(minsv,sv); nsv+=1; assert sv>0 and np.isfinite(sv)
    R=40.; sh=R*R*Dmax/(ellmin*ellmin); margin=float('inf'); nh=0
    for e in sorted(set([1e-4,1e-3,min(e0,.1*ellmin),.25*ellmin,.49*ellmin])):
        for fac in [1.,1.1,10.,100.]:
            for a in args:
                s=sh*fac*complex(math.cos(a),math.sin(a))
                for g in gs:
                    _,M=generic(g,s,e,L,D); assert np.isfinite(M).all()
                    for i in range(len(M)):
                        m=abs(M[i,i])-(np.sum(np.abs(M[i,:]))-abs(M[i,i])); margin=min(margin,float(m)); nh+=1
    assert margin>0
    out={'symbolic_k2_checks':symcheck(),'N2_matrix_max_abs_errors':me,'weighted_symmetry_errors':se,'Laplacian_eigenvalues':le,'capacity_eigenvalues_limit':ce,'finite_epsilon_capacity_min_eigenvalue':mince,'low_frequency_O_s2_ratios':lr,'sector_invertibility_sample_count':nsv,'sector_minimum_sampled_singular_value':minsv,'high_frequency_row_check_count':nh,'high_frequency_minimum_diagonal_dominance_margin':margin,'high_frequency_start':sh,'source_sha256':sha(__file__),'input_sha256':sha(IN),'environment':{'python':sys.version.split()[0],'platform':platform.platform(),'numpy':np.__version__,'sympy':sp.__version__},'parameters':cfg,'verdict':'PASS'}
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n'); print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__': main()
