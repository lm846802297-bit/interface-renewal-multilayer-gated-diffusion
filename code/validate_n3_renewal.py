#!/usr/bin/env python3
"""N=3 renewal validation: full-vs-reduced systems, mass and positivity."""
from __future__ import annotations
import hashlib, json, math, os, platform, sys, time
from pathlib import Path
from itertools import product
import numpy as np
import scipy
from scipy.linalg import eigvals, lu_factor, lu_solve, solve
from numpy.polynomial.legendre import leggauss

BOUNDS=np.array([0.0,0.25,0.50,0.75,1.0])
D=np.array([0.70,1.20,0.50,1.00])
ALPHA=np.array([1.30,0.60,0.90])
BETA=np.array([0.80,1.10,0.40])
S=0.70
N=3; M=2**N; NS=2*N
STATES=list(product([0,1],repeat=N))
IM=np.eye(M); I2=np.eye(2); ONE=np.ones(M)

Q=np.zeros((M,M))
for r in range(N):
    qr=np.array([[-BETA[r],ALPHA[r]],[BETA[r],-ALPHA[r]]],float)
    factors=[qr if k==r else I2 for k in range(N)]
    term=factors[0]
    for factor in factors[1:]: term=np.kron(term,factor)
    Q+=term
PC=[]; PO=[]; PM=[]; PP=[]
for r in range(N):
    pc=np.diag([1.0 if state[r]==0 else 0.0 for state in STATES])
    PC.append(pc); PO.append(IM-pc)
    PM.append(D[r]/(D[r]+D[r+1])); PP.append(D[r+1]/(D[r]+D[r+1]))

SPECTRAL=[]
for bits in STATES:
    E=np.array([[1.0]]); shift=0.0
    for r,b in enumerate(bits):
        lam=ALPHA[r]+BETA[r]
        E0=np.array([[ALPHA[r],ALPHA[r]],[BETA[r],BETA[r]]],float)/lam
        E=np.kron(E, np.eye(2)-E0 if b else E0)
        shift+=b*lam
    SPECTRAL.append((shift,E))

def matfun(fun):
    return sum((fun(S+shift)*E for shift,E in SPECTRAL),np.zeros((M,M)))

def scalar_green(j,x,y,z):
    lo,hi=BOUNDS[j],BOUNDS[j+1]; L=hi-lo; k=math.sqrt(z/D[j]); xl,xr=min(x,y),max(x,y)
    if j==0: return math.cosh(k*(xl-lo))*math.sinh(k*(hi-xr))/(D[j]*k*math.cosh(k*L))
    if j==N: return math.sinh(k*(xl-lo))*math.cosh(k*(hi-xr))/(D[j]*k*math.cosh(k*L))
    return math.sinh(k*(xl-lo))*math.sinh(k*(hi-xr))/(D[j]*k*math.sinh(k*L))

def green(j,x,y): return matfun(lambda z:scalar_green(j,x,y,z))

def scalar_fpt(j,r,y,z):
    lo,hi=BOUNDS[j],BOUNDS[j+1]; L=hi-lo; k=math.sqrt(z/D[j])
    if j==0 and r==0: return math.cosh(k*(y-lo))/math.cosh(k*L)
    if j==N and r==N-1: return math.cosh(k*(hi-y))/math.cosh(k*L)
    if r==j-1: return math.sinh(k*(hi-y))/math.sinh(k*L)
    if r==j: return math.sinh(k*(y-lo))/math.sinh(k*L)
    raise ValueError((j,r))

def fpt(j,r,y): return matfun(lambda z:scalar_fpt(j,r,y,z))

def source_list(eps):
    out=[]
    for r in range(N): out.extend([(r,BOUNDS[r+1]-eps),(r+1,BOUNDS[r+1]+eps)])
    return out

def neighbors(j,y):
    out=[]
    if j>0: out.append((j-1,'+',fpt(j,j-1,y)))
    if j<N: out.append((j,'-',fpt(j,j,y)))
    return out

def renewal_coefficients(eps):
    src=source_list(eps)
    Rs=[[np.zeros((M,M)) for _ in range(NS)] for _ in range(NS)]
    for i,(j,y) in enumerate(src):
        for r,side,F in neighbors(j,y):
            left=((PC[r] if side=='-' else np.zeros((M,M)))+PM[r]*PO[r])@F
            right=((PC[r] if side=='+' else np.zeros((M,M)))+PP[r]*PO[r])@F
            Rs[i][2*r]+=left; Rs[i][2*r+1]+=right
    return src,Rs

def make_reduced_solver(eps):
    src,Rs=renewal_coefficients(eps)
    H=np.zeros((NS*M,NS*M))
    for i in range(NS):
        H[i*M:(i+1)*M,i*M:(i+1)*M]=IM
        for k in range(NS): H[i*M:(i+1)*M,k*M:(k+1)*M]-=Rs[i][k].T
    lu,piv=lu_factor(H)
    def solve_sources(x):
        B=np.zeros((NS*M,M))
        for i,(j,y) in enumerate(src):
            G=green(j,x,y) if BOUNDS[j]<x<BOUNDS[j+1] else np.zeros((M,M))
            B[i*M:(i+1)*M,:]=G.T
        X=lu_solve((lu,piv),B)
        U=[X[i*M:(i+1)*M,:].T for i in range(NS)]
        Bs={}
        for r in range(N):
            Um,Up=U[2*r],U[2*r+1]
            Ubar=PM[r]*Um+PP[r]*Up
            Bs[(r,'-')]=Um@PC[r]+Ubar@PO[r]
            Bs[(r,'+')]=Up@PC[r]+Ubar@PO[r]
        return U,Bs
    return src,Rs,H,solve_sources

def solve_full(x,eps,src,Rs):
    H=np.eye(NS*M*M)
    for i in range(NS):
        for k in range(NS):
            H[i*M*M:(i+1)*M*M,k*M*M:(k+1)*M*M]-=np.kron(Rs[i][k].T,IM)
    b=np.zeros(NS*M*M)
    for i,(j,y) in enumerate(src):
        G=green(j,x,y) if BOUNDS[j]<x<BOUNDS[j+1] else np.zeros((M,M))
        b[i*M*M:(i+1)*M*M]=G.reshape(-1,order='F')
    v=solve(H,b)
    U=[v[i*M*M:(i+1)*M*M].reshape((M,M),order='F') for i in range(NS)]
    return U,H

def initial_resolvent(x,x0,solver):
    src,Rs,H,solve_sources=solver
    j=int(np.searchsorted(BOUNDS,x0,side='right')-1)
    U,Bs=solve_sources(x)
    out=green(j,x,x0) if BOUNDS[j]<x<BOUNDS[j+1] else np.zeros((M,M))
    if j>0: out+=Bs[(j-1,'+')]@fpt(j,j-1,x0)
    if j<N: out+=Bs[(j,'-')]@fpt(j,j,x0)
    return out

def integrate_mass(eps,x0=0.1325,nquad=24):
    solver=make_reduced_solver(eps); src=solver[0]
    nodes,weights=leggauss(nquad); mass=np.zeros((M,M)); min_entry=float('inf')
    for j in range(N+1):
        lo,hi=BOUNDS[j],BOUNDS[j+1]
        cuts=sorted(set([lo,hi]+[z for _,z in src if lo<z<hi]+([x0] if lo<x0<hi else [])))
        for left,right in zip(cuts[:-1],cuts[1:]):
            xs=0.5*(right-left)*nodes+0.5*(right+left)
            ws=0.5*(right-left)*weights
            for x,w in zip(xs,ws):
                R=initial_resolvent(float(x),x0,solver)
                mass+=w*R; min_entry=min(min_entry,float(R.min()))
    by_initial=ONE@mass
    return {'epsilon':eps,'mass_by_initial_gate_state':by_initial.tolist(),'mass_residual':float(np.max(np.abs(by_initial-ONE/S))),'minimum_resolvent_entry':min_entry,'reduced_system_condition_number':float(np.linalg.cond(solver[2]))}

def main():
    t0=time.perf_counter()
    qcol=(ONE@Q).tolist(); qeval=np.sort(np.real_if_close(np.linalg.eigvals(Q))).tolist()
    projector_sum=sum((E for _,E in SPECTRAL),np.zeros((M,M)))
    q_rebuild=sum((-shift)*E for shift,E in SPECTRAL)
    eps_values=[0.02,0.01]
    probes=[0.10,0.33,0.60,0.90]
    full_reduced=[]
    for eps in eps_values:
        src,Rs=renewal_coefficients(eps); solver=make_reduced_solver(eps)
        for x in probes:
            Ured,_=solver[3](x); Ufull,Hfull=solve_full(x,eps,src,Rs)
            err=max(float(np.linalg.norm(Ured[i]-Ufull[i],ord=np.inf)) for i in range(NS))
            full_reduced.append({'epsilon':eps,'x':x,'max_source_matrix_abs_difference':err,'full_384_condition_number':float(np.linalg.cond(Hfull))})
    mass_checks=[integrate_mass(eps) for eps in eps_values]
    benchmark={'N':N,'bounds':BOUNDS.tolist(),'diffusivities':D.tolist(),'alpha':ALPHA.tolist(),'beta':BETA.tolist(),'laplace_s':S,'gate_state_order':[''.join('O' if b else 'C' for b in st) for st in STATES],'epsilon_values':eps_values,'full_vs_reduced_probe_points':probes,'mass_initial_position':0.1325,'quadrature_order_per_smooth_segment':24}
    input_sha=hashlib.sha256(json.dumps(benchmark,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    cpu='unknown'
    try: cpu=next(line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if line.lower().startswith('model name'))
    except Exception: pass
    out={'benchmark':benchmark,'provenance':{'source_sha256':source_sha,'input_sha256':input_sha,'run_date':'2026-12-07','platform':platform.platform(),'architecture':platform.machine(),'cpu_model':cpu,'visible_cpu_count':os.cpu_count(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__},'generator':{'column_sums':qcol,'eigenvalues':qeval,'spectral_projector_sum_error':float(np.linalg.norm(projector_sum-IM,np.inf)),'spectral_reconstruction_error':float(np.linalg.norm(Q-q_rebuild,np.inf))},'full_vs_reduced':full_reduced,'mass_and_positivity':mass_checks,'runtime_seconds':time.perf_counter()-t0,'status':'N3_FULL_VS_REDUCED_AND_FINITE_EPSILON_MASS_CHECKS'}
    path=Path(__file__).with_name('n3_renewal_validation.json')
    path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
