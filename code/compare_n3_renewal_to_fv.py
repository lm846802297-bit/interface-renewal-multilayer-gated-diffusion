#!/usr/bin/env python3
"""Independent finite-volume cross-check for the N=3 renewal resolvent."""
from __future__ import annotations
import hashlib, json, os, platform, sys, time
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import spsolve
import validate_n3_renewal as renewal

X0=0.1325
PROBES=[0.10,0.32,0.47,0.61,0.82,0.91]
MESHES=[0.01,0.005,0.0025,0.00125]
EPSILONS=[0.01,0.005,0.0025,0.00125]

def finite_volume(h,x0):
    bounds=renewal.BOUNDS; lengths=np.diff(bounds)
    counts=np.rint(lengths/h).astype(int)
    assert np.max(np.abs(counts*h-lengths))<1e-12
    n=int(counts.sum()); m=renewal.M
    centers=(np.arange(n)+0.5)*h
    layer_id=np.repeat(np.arange(renewal.N+1),counts)
    L=lil_matrix((n*m,n*m),dtype=float)
    for i in range(n):
        for sig in range(m):
            row=i*m+sig
            for tau in range(m): L[row,i*m+tau]+=renewal.Q[sig,tau]
    for i in range(n-1):
        jl,jr=layer_id[i],layer_id[i+1]
        if jl==jr:
            conductance=renewal.D[jl]/h; gate=None
        else:
            gate=jl
            conductance=1.0/(h/(2*renewal.D[jl])+h/(2*renewal.D[jr]))
        for sig,state in enumerate(renewal.STATES):
            if gate is not None and state[gate]==0: continue
            left=i*m+sig; right=(i+1)*m+sig; rate=conductance/h
            L[left,left]-=rate; L[left,right]+=rate
            L[right,left]+=rate; L[right,right]-=rate
    L=L.tocsr()
    matrix=renewal.S*eye(n*m,format='csr')-L
    rhs=np.zeros((n*m,m))
    k=int(np.searchsorted(centers,x0))
    if k==0: rhs[:m,:]=np.eye(m)/h
    elif k==n: rhs[(n-1)*m:n*m,:]=np.eye(m)/h
    else:
        wl=(centers[k]-x0)/h; wr=1-wl
        rhs[(k-1)*m:k*m,:]=wl*np.eye(m)/h
        rhs[k*m:(k+1)*m,:]=wr*np.eye(m)/h
    values=spsolve(matrix,rhs).reshape(n,m,m)
    mass=h*values.sum(axis=(0,1))
    return centers,values,{
        'mass_by_initial_gate_state':mass.tolist(),
        'mass_residual':float(np.max(np.abs(mass-np.ones(m)/renewal.S))),
        'minimum_resolvent_entry':float(values.min()),
        'generator_column_sum_residual':float(np.max(np.abs(np.asarray(L.sum(axis=0)).ravel())))
    }

def interpolate(centers,values,x):
    return np.array([[np.interp(x,centers,values[:,i,j]) for j in range(renewal.M)] for i in range(renewal.M)])

def relative_error(a,b):
    return float(np.linalg.norm(a-b,ord='fro')/max(np.linalg.norm(b,ord='fro'),1e-15))

def main():
    t0=time.perf_counter()
    fv={h:finite_volume(h,X0) for h in MESHES}
    cfin,vfin,_=fv[MESHES[-1]]
    refs=[interpolate(cfin,vfin,x) for x in PROBES]
    fv_refinement=[]
    for h,(centers,values,diag) in fv.items():
        vals=[interpolate(centers,values,x) for x in PROBES]
        fv_refinement.append({'h':h,'max_probe_relative_difference_from_finest':max(relative_error(v,r) for v,r in zip(vals,refs)),**diag})
    renewal_comparison=[]
    for eps in EPSILONS:
        solver=renewal.make_reduced_solver(eps)
        errs=[relative_error(renewal.initial_resolvent(x,X0,solver),ref) for x,ref in zip(PROBES,refs)]
        renewal_comparison.append({'epsilon':eps,'relative_frobenius_errors_at_probes':errs,'max_relative_error':max(errs),'reduced_system_condition_number':float(np.linalg.cond(solver[2]))})
    slope=float(np.polyfit(np.log(EPSILONS),np.log([q['max_relative_error'] for q in renewal_comparison]),1)[0])
    benchmark={'N':renewal.N,'bounds':renewal.BOUNDS.tolist(),'diffusivities':renewal.D.tolist(),'alpha':renewal.ALPHA.tolist(),'beta':renewal.BETA.tolist(),'laplace_s':renewal.S,'x0':X0,'probe_points':PROBES,'finite_volume_meshes':MESHES,'renewal_epsilons':EPSILONS,'gate_state_order':[''.join('O' if b else 'C' for b in st) for st in renewal.STATES],'finite_volume_interface_rule':'harmonic Fick conductance if gate open; zero conductance if gate closed'}
    input_sha=hashlib.sha256(json.dumps(benchmark,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    dep_sha=hashlib.sha256(Path(renewal.__file__).read_bytes()).hexdigest()
    cpu='unknown'
    try: cpu=next(line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if line.lower().startswith('model name'))
    except Exception: pass
    out={'benchmark':benchmark,'provenance':{'source_sha256':source_sha,'renewal_dependency_sha256':dep_sha,'input_sha256':input_sha,'run_date':'2026-12-07','platform':platform.platform(),'architecture':platform.machine(),'cpu_model':cpu,'visible_cpu_count':os.cpu_count(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__},'finite_volume_refinement':fv_refinement,'renewal_to_finite_volume':renewal_comparison,'empirical_epsilon_slope':slope,'runtime_seconds':time.perf_counter()-t0,'status':'N3_INDEPENDENT_FV_CROSSCHECK_AT_FIXED_LAPLACE_S; RESOLVENT_LIMIT_SUPPORTED_NUMERICALLY'}
    path=Path(__file__).with_name('n3_renewal_fv_comparison.json')
    path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
