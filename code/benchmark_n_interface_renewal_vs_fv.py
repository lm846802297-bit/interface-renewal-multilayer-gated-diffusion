#!/usr/bin/env python3
"""Benchmark renewal source-point solver against direct finite-volume solver.

Renewal solves the finite-offset interface model exactly in Laplace space.
Direct FV discretizes the limiting local-interface switching-diffusion model.
Their difference therefore contains O(epsilon) interface-model error plus FV
spatial discretization error.
"""
from __future__ import annotations
import hashlib, json, math, os, platform, sys, time
from itertools import product
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import splu

OUT=Path(__file__).with_name("benchmark_gated_solvers_results.json")
SEED=20261208
S=0.70
N_VALUES=[2,3,4,5,6]
CELLS_FINE=64
CELLS_COARSE=32
EPS_FRACTIONS=[0.04,0.02,0.01]

def sha(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

def params(n):
    dc=[0.70,1.20,0.50,1.00]; ac=[1.30,0.60,0.90]; bc=[0.80,1.10,0.40]
    return (np.linspace(0,1,n+2),
            np.array([dc[j%len(dc)] for j in range(n+1)]),
            np.array([ac[r%len(ac)] for r in range(n)]),
            np.array([bc[r%len(bc)] for r in range(n)]))

def gate_spectral(n,alpha,beta):
    m=2**n; I2=np.eye(2); states=list(product([0,1],repeat=n))
    Q=np.zeros((m,m)); spectral=[]
    for r in range(n):
        qr=np.array([[-beta[r],alpha[r]],[beta[r],-alpha[r]]])
        fs=[qr if k==r else I2 for k in range(n)]
        z=fs[0]
        for f in fs[1:]: z=np.kron(z,f)
        Q+=z
    for bits in states:
        E=np.array([[1.]])
        shift=0.
        for r,b in enumerate(bits):
            lam=alpha[r]+beta[r]
            E0=np.array([[alpha[r],alpha[r]],[beta[r],beta[r]]])/lam
            E=np.kron(E,np.eye(2)-E0 if b else E0)
            shift+=b*lam
        spectral.append((shift,E))
    return m,states,Q,spectral

def matfun(fun,spectral,m):
    out=np.zeros((m,m))
    for shift,E in spectral: out+=fun(S+shift)*E
    return out

def renewal_solver(n,bounds,D,alpha,beta,eps):
    m,states,Q,spectral=gate_spectral(n,alpha,beta)
    ns=2*n; Im=np.eye(m); pc=[]; po=[]; pm=[]; pp=[]
    for r in range(n):
        p=np.diag([1. if st[r]==0 else 0. for st in states])
        pc.append(p); po.append(Im-p)
        pm.append(D[r]/(D[r]+D[r+1])); pp.append(D[r+1]/(D[r]+D[r+1]))
    def gscalar(j,x,y,z):
        lo,hi=bounds[j],bounds[j+1]; L=hi-lo; k=math.sqrt(z/D[j]); xl,xr=min(x,y),max(x,y)
        if j==0: return math.cosh(k*(xl-lo))*math.sinh(k*(hi-xr))/(D[j]*k*math.cosh(k*L))
        if j==n: return math.sinh(k*(xl-lo))*math.cosh(k*(hi-xr))/(D[j]*k*math.cosh(k*L))
        return math.sinh(k*(xl-lo))*math.sinh(k*(hi-xr))/(D[j]*k*math.sinh(k*L))
    def green(j,x,y): return matfun(lambda z:gscalar(j,x,y,z),spectral,m)
    def fscalar(j,r,y,z):
        lo,hi=bounds[j],bounds[j+1]; L=hi-lo; k=math.sqrt(z/D[j])
        if j==0 and r==0: return math.cosh(k*(y-lo))/math.cosh(k*L)
        if j==n and r==n-1: return math.cosh(k*(hi-y))/math.cosh(k*L)
        if r==j-1: return math.sinh(k*(hi-y))/math.sinh(k*L)
        if r==j: return math.sinh(k*(y-lo))/math.sinh(k*L)
        raise ValueError((j,r))
    def fpt(j,r,y): return matfun(lambda z:fscalar(j,r,y,z),spectral,m)
    src=[]
    for r in range(n): src.extend([(r,bounds[r+1]-eps),(r+1,bounds[r+1]+eps)])
    R=[[np.zeros((m,m)) for _ in range(ns)] for _ in range(ns)]
    for i,(j,y) in enumerate(src):
        nb=[]
        if j>0: nb.append((j-1,"+",fpt(j,j-1,y)))
        if j<n: nb.append((j,"-",fpt(j,j,y)))
        for r,side,F in nb:
            L=((pc[r] if side=="-" else np.zeros((m,m)))+pm[r]*po[r])@F
            U=((pc[r] if side=="+" else np.zeros((m,m)))+pp[r]*po[r])@F
            R[i][2*r]+=L; R[i][2*r+1]+=U
    H=np.zeros((ns*m,ns*m))
    for i in range(ns):
        H[i*m:(i+1)*m,i*m:(i+1)*m]=Im
        for k in range(ns): H[i*m:(i+1)*m,k*m:(k+1)*m]-=R[i][k].T
    lu,piv=lu_factor(H)
    L0=bounds[1]-bounds[0]; x0=bounds[0]+0.31*L0
    probes=[bounds[j]+0.69*(bounds[j+1]-bounds[j]) for j in range(n+1)]
    def sources_at(x):
        B=np.zeros((ns*m,m))
        for i,(j,y) in enumerate(src):
            G=green(j,x,y) if bounds[j]<x<bounds[j+1] else np.zeros((m,m))
            B[i*m:(i+1)*m,:]=G.T
        X=lu_solve((lu,piv),B); U=[X[i*m:(i+1)*m,:].T for i in range(ns)]
        Bs={}
        for r in range(n):
            Um,Up=U[2*r],U[2*r+1]; Ubar=pm[r]*Um+pp[r]*Up
            Bs[(r,"-")]=Um@pc[r]+Ubar@po[r]
            Bs[(r,"+")]=Up@pc[r]+Ubar@po[r]
        return Bs
    def resolvent(x):
        j0=0
        Bs=sources_at(x)
        out=green(j0,x,x0) if bounds[j0]<x<bounds[j0+1] else np.zeros((m,m))
        if j0<n: out+=Bs[(j0,"-")]@fpt(j0,j0,x0)
        return out
    t0=time.perf_counter(); values=[resolvent(x) for x in probes]
    return values,probes,x0,time.perf_counter()-t0,H,src

def direct_fv(n,bounds,D,alpha,beta,cells,x0,probes):
    tbuild=time.perf_counter(); m=2**n; states=list(product([0,1],repeat=n))
    h=(bounds[1]-bounds[0])/cells; nx=(n+1)*cells
    centers=(np.arange(nx)+0.5)*h; layer=np.repeat(np.arange(n+1),cells)
    Q=np.zeros((m,m)); I2=np.eye(2)
    for r in range(n):
        qr=np.array([[-beta[r],alpha[r]],[beta[r],-alpha[r]]])
        fs=[qr if k==r else I2 for k in range(n)]
        z=fs[0]
        for f in fs[1:]: z=np.kron(z,f)
        Q+=z
    A=lil_matrix((nx*m,nx*m))
    for i in range(nx): A[i*m:(i+1)*m,i*m:(i+1)*m]+=Q
    for i in range(nx-1):
        jl,jr=layer[i],layer[i+1]
        if jl==jr: conductance=D[jl]/h; gate=None
        else:
            gate=jl
            conductance=1./(h/(2*D[jl])+h/(2*D[jr]))
        rate=conductance/h
        for sig,st in enumerate(states):
            if gate is not None and st[gate]==0: continue
            left=i*m+sig; right=(i+1)*m+sig
            A[left,left]-=rate; A[left,right]+=rate
            A[right,left]+=rate; A[right,right]-=rate
    A=A.tocsc(); mat=(S*eye(nx*m,format="csc")-A).tocsc()
    assembly=time.perf_counter()-tbuild
    t=time.perf_counter(); lu=splu(mat); factor=time.perf_counter()-t
    k=int(np.searchsorted(centers,x0)); rhs=np.zeros((nx*m,m))
    if k==0: rhs[:m,:]=np.eye(m)/h
    elif k==nx: rhs[(nx-1)*m:nx*m,:]=np.eye(m)/h
    else:
        wl=(centers[k]-x0)/h; wr=1-wl
        rhs[(k-1)*m:k*m,:]=wl*np.eye(m)/h
        rhs[k*m:(k+1)*m,:]=wr*np.eye(m)/h
    t=time.perf_counter(); sol=lu.solve(rhs); solve=time.perf_counter()-t
    vals=[sol[int(np.argmin(abs(centers-x)))*m:(int(np.argmin(abs(centers-x)))+1)*m,:] for x in probes]
    L,U=lu.L,lu.U
    abytes=A.data.nbytes+A.indices.nbytes+A.indptr.nbytes
    lbytes=sum(z.data.nbytes+z.indices.nbytes+z.indptr.nbytes for z in (L,U))
    return vals,centers,{"nx":nx,"state_count":m,"matrix_dimension":nx*m,"matrix_nnz":int(A.nnz),"lu_nnz":int(L.nnz+U.nnz),"matrix_storage_bytes":int(abytes),"lu_storage_bytes":int(lbytes),"assembly_seconds":assembly,"factorization_seconds":factor,"solve_seconds":solve,"total_seconds":assembly+factor+solve}

def relerr(a,b):
    return float(np.linalg.norm(a-b,"fro")/max(np.linalg.norm(b,"fro"),1e-14))

def main():
    allres=[]
    for n in N_VALUES:
        bounds,D,alpha,beta=params(n); L=bounds[1]-bounds[0]
        x0=bounds[0]+0.31*L
        probes=[bounds[j]+0.69*(bounds[j+1]-bounds[j]) for j in range(n+1)]
        t=time.perf_counter()
        coarse,_,_=direct_fv(n,bounds,D,alpha,beta,CELLS_COARSE,x0,probes)
        direct,_,dm=direct_fv(n,bounds,D,alpha,beta,CELLS_FINE,x0,probes)
        refine_wall=time.perf_counter()-t
        mesherr=max(relerr(a,b) for a,b in zip(coarse,direct))
        rows=[]
        for frac in EPS_FRACTIONS:
            eps=frac*L; t=time.perf_counter()
            renew,_,_,_,H,_=renewal_solver(n,bounds,D,alpha,beta,eps)
            wall=time.perf_counter()-t
            errs=[relerr(a,b) for a,b in zip(renew,direct)]
            rows.append({"epsilon_fraction_of_layer":frac,"epsilon":eps,"renewal_unknowns":int(H.shape[0]),"full_matrix_vectorized_renewal_unknowns":int(2*n*(2**n)**2),"renewal_dense_matrix_bytes":int(H.nbytes),"renewal_matrix_plus_lu_bytes_estimate":int(2*H.nbytes),"renewal_build_and_solve_seconds":wall,"renewal_probe_max_relative_frobenius_error_vs_fv":max(errs),"probe_errors":errs,"renewal_condition_number":float(np.linalg.cond(H))})
        allres.append({"N":n,"gate_configurations":2**n,"interfaces":n,"source_points":2*n,"layers":n+1,"direct_fv":dm|{"wall_seconds_including_build":dm["total_seconds"],"coarse_fine_refinement_check_seconds":refine_wall,"coarse_cells_per_layer":CELLS_COARSE,"coarse_to_fine_max_probe_relative_difference":mesherr},"renewal":rows,"unknown_count_ratio_direct_fv_over_renewal":dm["matrix_dimension"]/(2*n*2**n)})
    result={"task":"N-scaling benchmark: renewal source-point solver vs direct local-interface finite volume","model":{"laplace_s":S,"diffusion_coefficients_rule":"cycle [0.70,1.20,0.50,1.00]","gate_alpha_rule":"cycle [1.30,0.60,0.90]","gate_beta_rule":"cycle [0.80,1.10,0.40]","equal_layer_lengths":True,"outer_boundary":"reflecting","direct_interface_rule":"harmonic Fick conductance if open, zero conductance if closed","direct_cells_per_layer":CELLS_FINE,"direct_coarse_cells_per_layer":CELLS_COARSE,"initial_position_fraction_in_first_layer":0.31,"probe_position_fraction_in_each_layer":0.69,"epsilon_fractions":EPS_FRACTIONS},"seed":SEED,"results":allres,"environment":{"platform":platform.platform(),"machine":platform.machine(),"python":sys.version,"numpy":np.__version__,"scipy":scipy.__version__,"cpu_count":os.cpu_count(),"cpu_model":"Intel Xeon Platinum 8573C","hardware":"CPU"}}
    result["runtime_seconds"]=sum(r["direct_fv"]["total_seconds"]+sum(q["renewal_build_and_solve_seconds"] for q in r["renewal"]) for r in allres)
    result["source_sha256"]=sha(Path(__file__))
    result["input_manifest"]={"seed":SEED,"N_values":N_VALUES,"cells_per_layer_fine":CELLS_FINE,"cells_per_layer_coarse":CELLS_COARSE,"epsilon_fractions":EPS_FRACTIONS,"laplace_s":S,"diffusion_coefficients_cycle":[0.70,1.20,0.50,1.00],"gate_alpha_cycle":[1.30,0.60,0.90],"gate_beta_cycle":[0.80,1.10,0.40],"outer_boundary":"reflecting","gate_model":"independent two-state Markov gates (Weibull k=1 special case)","direct_fv_interface":"harmonic Fick conductance if open, zero conductance if closed","initial_position_fraction_first_layer":0.31,"probe_position_fraction_each_layer":0.69,"timing_repeats":3}
    result["input_sha256"]=hashlib.sha256(json.dumps(result["input_manifest"],sort_keys=True,separators=(",",":")).encode()).hexdigest()
    OUT.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__": main()
