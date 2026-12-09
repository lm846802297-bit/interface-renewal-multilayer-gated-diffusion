#!/usr/bin/env python3
"""Compare independent Gillespie CTMC trajectories with the N=3 FV resolvent."""
from __future__ import annotations
import csv, hashlib, json, os, platform, sys, time
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import spsolve
import validate_n3_renewal as renewal

H=0.0625
X0=0.1325
TMAX=12.0
NTRAJ=5000
SEED=20261207
RAW=Path(__file__).with_name('n3_gate_mc_raw.csv')

def deterministic_fv():
    n=16; m=renewal.M; h=H
    centers=(np.arange(n)+0.5)*h
    layer_id=np.arange(n)//4
    L=lil_matrix((n*m,n*m),dtype=float)
    for i in range(n):
        for sig in range(m):
            row=i*m+sig
            for tau in range(m): L[row,i*m+tau]+=renewal.Q[sig,tau]
    for i in range(n-1):
        jl,jr=layer_id[i],layer_id[i+1]
        if jl==jr: conductance=renewal.D[jl]/h; gate=None
        else:
            gate=jl
            conductance=1.0/(h/(2*renewal.D[jl])+h/(2*renewal.D[jr]))
        for sig,state in enumerate(renewal.STATES):
            if gate is not None and state[gate]==0: continue
            left=i*m+sig; right=(i+1)*m+sig; rate=conductance/h
            L[left,left]-=rate; L[left,right]+=rate
            L[right,left]+=rate; L[right,right]-=rate
    L=L.tocsr()
    A=renewal.S*eye(n*m,format='csr')-L
    rhs=np.zeros((n*m,m))
    cellL,cellR=1,2
    xleft=(cellL+0.5)*h; xright=(cellR+0.5)*h
    wL=(xright-X0)/h; wR=1-wL
    rhs[cellL*m:(cellL+1)*m,:]=wL*np.eye(m)/h
    rhs[cellR*m:(cellR+1)*m,:]=wR*np.eye(m)/h
    values=spsolve(A,rhs).reshape(n,m,m)
    return centers,values,{'fv_mass_residual':float(np.max(np.abs(h*values.sum(axis=(0,1))-np.ones(m)/renewal.S))),'fv_minimum':float(values.min()),'fv_generator_colsum_residual':float(np.max(np.abs(np.asarray(L.sum(axis=0)).ravel())))}

def read_mc():
    n=16; m=renewal.M
    mc=np.zeros((n,m,m)); se=np.zeros((n,m,m))
    with RAW.open() as f:
        reader=csv.DictReader(f)
        for row in reader:
            g0=int(row['initial_gate']); cell=int(row['cell']); g=int(row['current_gate'])
            mc[cell,g,g0]=float(row['mean_discounted_occupation'])
            se[cell,g,g0]=float(row['se_discounted_occupation'])
    return mc,se

def main():
    t0=time.perf_counter()
    centers,fv,diag=deterministic_fv()
    mc_occ,se_occ=read_mc()
    mc,se=mc_occ/H,se_occ/H
    diff=mc-fv
    rel=float(np.linalg.norm(diff)/np.linalg.norm(fv))
    abs_err=float(np.max(np.abs(diff)))
    positive_se=se>0
    z=np.zeros_like(diff); z[positive_se]=diff[positive_se]/se[positive_se]
    zvals=np.abs(z[positive_se])
    cell_mass=mc_occ.sum(axis=(0,1))
    finite_time_target=(1-np.exp(-renewal.S*TMAX))/renewal.S
    expected_tail=np.exp(-renewal.S*TMAX)/renewal.S
    raw_sha=hashlib.sha256(RAW.read_bytes()).hexdigest()
    source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    cxx_sha=hashlib.sha256(Path(__file__).with_name('n3_gate_mc.cpp').read_bytes()).hexdigest()
    input_manifest={'N':3,'h':H,'TMAX':TMAX,'ntraj_per_initial_gate':NTRAJ,'seed':SEED,'x0':X0,'s':renewal.S,'bounds':renewal.BOUNDS.tolist(),'D':renewal.D.tolist(),'alpha':renewal.ALPHA.tolist(),'beta':renewal.BETA.tolist(),'gate_order':[''.join('O' if b else 'C' for b in st) for st in renewal.STATES]}
    input_sha=hashlib.sha256(json.dumps(input_manifest,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    cpu='unknown'
    try: cpu=next(line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if line.lower().startswith('model name'))
    except Exception: pass
    out={'benchmark':input_manifest,'provenance':{'python_source_sha256':source_sha,'cpp_source_sha256':cxx_sha,'raw_mc_csv_sha256':raw_sha,'input_sha256':input_sha,'run_date':'2026-12-07','platform':platform.platform(),'architecture':platform.machine(),'cpu_model':cpu,'visible_cpu_count':os.cpu_count(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'compiler':'g++ -O3 -std=c++17 -march=native'},'finite_volume':diag,'monte_carlo':{'relative_frobenius_error_vs_fv':rel,'maximum_absolute_entry_error':abs_err,'mean_absolute_z_score':float(np.mean(zvals)),'median_absolute_z_score':float(np.median(zvals)),'fraction_entries_within_2_standard_errors':float(np.mean(zvals<=2.0)),'minimum_mc_entry':float(mc.min()),'minimum_standard_error':float(se.min()),'integrated_mass_by_initial_gate_state':cell_mass.tolist(),'finite_time_mass_target':finite_time_target,'analytic_tail_mass_after_TMAX':expected_tail,'max_mass_residual_vs_finite_time_target':float(np.max(np.abs(cell_mass-finite_time_target)))},'runtime_seconds':time.perf_counter()-t0,'status':'INDEPENDENT_GILLESPIE_CTMC_CHECK_OF_FINITE_VOLUME_SWITCHING_DIFFUSION'}
    path=Path(__file__).with_name('n3_mc_fv_comparison.json')
    path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
