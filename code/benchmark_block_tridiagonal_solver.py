#!/usr/bin/env python3
"""Reproduce the interface-paired block-Thomas algebra check.

The renewal coefficient matrix is built by the existing N-interface benchmark
module. Deterministic multiple right-hand sides are then solved by block Thomas,
dense LU, and sparse SuperLU, and compared by residual and solution difference.
"""
from __future__ import annotations
import hashlib, json, platform, sys, time
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import lu_factor, lu_solve, norm
from scipy.sparse import csc_matrix, bmat
from scipy.sparse.linalg import splu
from threadpoolctl import threadpool_limits
import benchmark_n_interface_renewal_vs_fv as base

SEED=20261208
REPEATS=5

def build_bands(N,eps_fraction=0.02,make_dense=True):
    bounds,D,alpha,beta=base.params(N)
    M,states,Q,spectral=base.gate_spectral(N,alpha,beta)
    Im=np.eye(M); ns=2*N; b=2*M
    pc=[]; po=[]; pm=[]; pp=[]
    for r in range(N):
        p=np.diag([1.0 if st[r]==0 else 0.0 for st in states])
        pc.append(p); po.append(Im-p)
        pm.append(D[r]/(D[r]+D[r+1])); pp.append(D[r+1]/(D[r]+D[r+1]))
    def fscalar(j,r,y,z):
        lo,hi=bounds[j],bounds[j+1]; L=hi-lo; k=np.sqrt(z/D[j])
        if j==0 and r==0: return np.cosh(k*(y-lo))/np.cosh(k*L)
        if j==N and r==N-1: return np.cosh(k*(hi-y))/np.cosh(k*L)
        if r==j-1: return np.sinh(k*(hi-y))/np.sinh(k*L)
        if r==j: return np.sinh(k*(y-lo))/np.sinh(k*L)
        raise ValueError((j,r))
    def fpt(j,r,y):
        return base.matfun(lambda z:fscalar(j,r,y,z),spectral,M)
    eps=eps_fraction*(bounds[1]-bounds[0])
    src=[]
    for r in range(N): src.extend([(r,bounds[r+1]-eps),(r+1,bounds[r+1]+eps)])
    diag=[np.zeros((b,b)) for _ in range(N)]
    lower=[np.zeros((b,b)) for _ in range(N-1)]
    upper=[np.zeros((b,b)) for _ in range(N-1)]
    for i,(j,y) in enumerate(src):
        pi=i//2; si=i%2
        row=slice(si*M,(si+1)*M)
        neigh=[]
        if j>0: neigh.append((j-1,"+",fpt(j,j-1,y)))
        if j<N: neigh.append((j,"-",fpt(j,j,y)))
        for r,side,F in neigh:
            L=((pc[r] if side=="-" else np.zeros((M,M)))+pm[r]*po[r])@F
            U=((pc[r] if side=="+" else np.zeros((M,M)))+pp[r]*po[r])@F
            for target,A in ((2*r,L),(2*r+1,U)):
                pj=target//2; sj=target%2
                col=slice(sj*M,(sj+1)*M); val=-A.T
                if pi==pj: diag[pi][row,col]+=val
                elif pi==pj+1: lower[pi-1][row,col]+=val
                elif pi+1==pj: upper[pi][row,col]+=val
                else: raise RuntimeError("non-tridiagonal coupling")
    for i in range(N): diag[i]+=np.eye(b)
    H=None
    if make_dense:
        H=np.zeros((N*b,N*b))
        for i in range(N):
            H[i*b:(i+1)*b,i*b:(i+1)*b]=diag[i]
            if i: H[i*b:(i+1)*b,(i-1)*b:i*b]=lower[i-1]
            if i<N-1: H[i*b:(i+1)*b,(i+1)*b:(i+2)*b]=upper[i]
    return diag,lower,upper,H,M,N


def factor_block(diag,lower,upper):
    lu=[]; piv=[]; mult=[]; cp=[x.copy() for x in upper]
    for i in range(len(diag)):
        S=diag[i].copy()
        if i:
            Mi=lu_solve((lu[i-1],piv[i-1]),lower[i-1].T,trans=1).T
            mult.append(Mi); S-=Mi@cp[i-1]
        a,b=lu_factor(S); lu.append(a); piv.append(b)
    return lu,piv,mult,cp

def solve_block(factor,rhs):
    lu,piv,mult,cp=factor
    d=[x.copy() for x in rhs]
    for i in range(1,len(lu)): d[i]-=mult[i-1]@d[i-1]
    x=[None]*len(lu)
    x[-1]=lu_solve((lu[-1],piv[-1]),d[-1])
    for i in range(len(lu)-2,-1,-1):
        x[i]=lu_solve((lu[i],piv[i]),d[i]-cp[i]@x[i+1])
    return x

def median_run(fn):
    ts=[]; val=None
    for _ in range(REPEATS):
        t=time.perf_counter(); val=fn(); ts.append(time.perf_counter()-t)
    return val,float(np.median(ts)),ts

def main():
    rng=np.random.default_rng(SEED); rows=[]
    for N in range(2,9):
        diag,lower,upper,H,M,_=build_bands(N,make_dense=(N<=6))
        b=2*M
        off=0.0
        nrhs=N+1
        rhs=[rng.standard_normal((b,M*nrhs)) for _ in range(N)]
        (fac,xb),bt,bt_runs=median_run(lambda:(lambda f:(f,solve_block(f,rhs)))(factor_block(diag,lower,upper)))
        # Dense baseline
        if H is not None:
            (dlu,xd),dt,d_runs=median_run(lambda:(lambda z:(z,lu_solve(z,np.vstack(rhs))))(lu_factor(H)))
        else:
            xd=None; dt=None; d_runs=[]
        # Sparse baseline assembled directly from the three block bands
        hs=bmat([[csc_matrix(diag[i]) if i==j else
                  (csc_matrix(lower[i-1]) if i==j+1 else
                   (csc_matrix(upper[i]) if j==i+1 else None))
                  for j in range(N)] for i in range(N)],format="csc")
        (slu,xs),st,s_runs=median_run(lambda:(lambda z:(z,z.solve(np.vstack(rhs))))(splu(hs)))
        # Block residual in the original dense system.
        xbm=np.vstack(xb)
        residual_blocks=[]
        for i in range(N):
            ri=diag[i]@xb[i]
            if i: ri+=lower[i-1]@xb[i-1]
            if i<N-1: ri+=upper[i]@xb[i+1]
            residual_blocks.append(ri-rhs[i])
        res=float(norm(np.vstack(residual_blocks))/max(norm(np.vstack(rhs)),1e-300))
        dense_diff=float(norm(xbm-xd)/max(norm(xd),1e-300)) if xd is not None else None
        sparse_diff=float(norm(xbm-xs)/max(norm(xs),1e-300))
        rows.append({"N":N,"gate_configurations":M,"unknowns":N*b,"block_size":b,
          "max_off_tridiagonal_block_entry":off,"block_thomas_median_seconds":bt,
          "dense_lu_median_seconds":dt,"sparse_lu_median_seconds":st,
          "dense_to_block_speedup":(dt/bt if dt is not None else None),"sparse_to_block_speedup":st/bt,
          "block_vs_dense_relative_difference":dense_diff,
          "block_vs_sparse_relative_difference":sparse_diff,
          "block_relative_residual":res,
          "block_runs_seconds":bt_runs,"dense_runs_seconds":d_runs,"sparse_runs_seconds":s_runs})
    print(json.dumps({"seed":SEED,"repeats":REPEATS,"results":rows,
      "environment":{"platform":platform.platform(),"python":sys.version,
      "numpy":np.__version__,"scipy":scipy.__version__}},indent=2))

if __name__=="__main__":
    with threadpool_limits(limits=1,user_api="blas"): main()
