#!/usr/bin/env python3
"""N=3 first-passage transform from nonlocal reset BVP and Talbot inversion."""
from __future__ import annotations
import hashlib, json, math, os, platform, sys, time
from pathlib import Path
from itertools import product
import numpy as np
import scipy
from scipy.linalg import solve, eigh
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import expm_multiply, spsolve

N=3; M=2**N
BOUNDS=np.array([0.0,0.25,0.50,0.75,1.0])
D=np.array([0.70,1.20,0.50,1.00])
ALPHA=np.array([1.30,0.60,0.90])
BETA=np.array([0.80,1.10,0.40])
X0=0.1325
EPSILONS=[0.005,0.0025,0.00125]
TIMES=[0.10,0.25,0.50,1.0,2.0,4.0,8.0,12.0]
DEGREES=[24,32]
FV_MESHES=[0.0125,0.00625,0.003125]
STATES=list(product([0,1],repeat=N))
I2=np.eye(2); IM=np.eye(M); ONE=np.ones(M)
Q=np.zeros((M,M))
for r in range(N):
    qr=np.array([[-BETA[r],ALPHA[r]],[BETA[r],-ALPHA[r]]],float)
    factors=[qr if k==r else I2 for k in range(N)]
    term=factors[0]
    for factor in factors[1:]: term=np.kron(term,factor)
    Q+=term
# Spectral projectors of Q^T for the backward generator.
SPECTRAL=[]
for bits in STATES:
    E=np.array([[1.0]])
    shift=0.0
    for r,b in enumerate(bits):
        lam=ALPHA[r]+BETA[r]
        E0=np.array([[ALPHA[r],ALPHA[r]],[BETA[r],BETA[r]]],float)/lam
        E=np.kron(E,np.eye(2)-E0 if b else E0)
        shift+=b*lam
    SPECTRAL.append((shift,E.T.astype(complex)))

TOTAL=2*(N+1)*M

def basis_matrices(j,x,s):
    lo,hi=BOUNDS[j],BOUNDS[j+1]
    d=x-lo
    C=np.zeros((M,M),complex); S=np.zeros((M,M),complex)
    KS=np.zeros((M,M),complex); KC=np.zeros((M,M),complex)
    for shift,E in SPECTRAL:
        k=np.sqrt((complex(s)+shift)/D[j])
        C+=np.cosh(k*d)*E
        if abs(k)<1e-10:
            sk=d
        else:
            sk=np.sinh(k*d)/k
        S+=sk*E
        KS+=k*np.sinh(k*d)*E
        KC+=np.cosh(k*d)*E
    U=np.zeros((M,TOTAL),complex)
    V=np.zeros((M,TOTAL),complex)
    start=2*j*M
    U[:,start:start+M]=C
    U[:,start+M:start+2*M]=S
    V[:,start:start+M]=KS
    V[:,start+M:start+2*M]=KC
    return U,V

def solve_fpt_transform(s,eps=None):
    """Return E[e^{-sT}] for each initial gate state.

    eps=None selects the limiting local interface conditions.
    finite eps selects the exact nonlocal restart conditions.
    """
    rows=[]; rhs=[]
    # Reflecting left endpoint.
    _,V0=basis_matrices(0,BOUNDS[0],s)
    rows.extend(V0); rhs.extend([0.0]*M)
    # Absorbing right endpoint: hitting time is zero there.
    UN,_=basis_matrices(N,BOUNDS[-1],s)
    rows.extend(UN); rhs.extend([1.0]*M)
    for r in range(N):
        a=BOUNDS[r+1]
        UL,VL=basis_matrices(r,a,s)
        UR,VR=basis_matrices(r+1,a,s)
        if eps is None:
            # Local limiting boundary conditions.
            for sig,state in enumerate(STATES):
                e=np.zeros(M); e[sig]=1.0
                if state[r]==0:
                    rows.append(e@VL); rhs.append(0.0)
                    rows.append(e@VR); rhs.append(0.0)
                else:
                    rows.append(e@(UL-UR)); rhs.append(0.0)
                    rows.append(e@(D[r]*VL-D[r+1]*VR)); rhs.append(0.0)
        else:
            ULm,_=basis_matrices(r,a-eps,s)
            URp,_=basis_matrices(r+1,a+eps,s)
            pminus=D[r]/(D[r]+D[r+1])
            pplus=D[r+1]/(D[r]+D[r+1])
            avg=pminus*ULm+pplus*URp
            for sig,state in enumerate(STATES):
                e=np.zeros(M); e[sig]=1.0
                if state[r]==0:
                    rows.append(e@(UL-ULm)); rhs.append(0.0)
                    rows.append(e@(UR-URp)); rhs.append(0.0)
                else:
                    rows.append(e@(UL-avg)); rhs.append(0.0)
                    rows.append(e@(UR-avg)); rhs.append(0.0)
    A=np.vstack(rows)
    b=np.asarray(rhs,dtype=complex)
    if A.shape!=(TOTAL,TOTAL):
        raise RuntimeError(f"boundary system shape {A.shape}, expected {(TOTAL,TOTAL)}")
    coeff=solve(A,b,assume_a='gen')
    U0,_=basis_matrices(0,X0,s)
    return U0@coeff, float(np.linalg.cond(A))

def talbot_nodes_weights(t,degree):
    r=2.0*degree/5.0
    p=np.empty(degree,complex); gamma=np.empty(degree,complex)
    p[0]=r/t; gamma[0]=np.exp(r)/2.0
    for k in range(1,degree):
        theta=k*np.pi/degree
        cot=1.0/np.tan(theta)
        delta=r*theta*(cot+1j)
        p[k]=delta/t
        gamma[k]=np.exp(delta)*(1.0+1j*theta*(1.0+cot*cot)-1j*cot)
    return p,gamma,2.0/(5.0*t)

def invert_transform(eps,t,degree,kind='density'):
    ps,gs,factor=talbot_nodes_weights(t,degree)
    accum=np.zeros(M,complex)
    for p,g in zip(ps,gs):
        f,_=solve_fpt_transform(p,eps)
        if kind=='cdf': f=f/p
        accum+=g*f
    return factor*np.real(accum)

def fv_generator(h):
    lengths=np.diff(BOUNDS); counts=np.rint(lengths/h).astype(int)
    if np.max(np.abs(counts*h-lengths))>1e-12: raise ValueError('mesh must divide every layer')
    n=int(counts.sum()); layer=np.repeat(np.arange(N+1),counts)
    L=lil_matrix((n*M,n*M),dtype=float)
    for i in range(n):
        for sig in range(M):
            row=i*M+sig
            for tau in range(M): L[row,i*M+tau]+=Q[sig,tau]
    for i in range(n-1):
        jl,jr=layer[i],layer[i+1]
        if jl==jr: g=D[jl]/h
        else: g=1.0/(h/(2*D[jl])+h/(2*D[jr]))
        for sig,state in enumerate(STATES):
            if jl!=jr and state[jl]==0: continue
            left=i*M+sig; right=(i+1)*M+sig; rate=g/h
            L[left,left]-=rate; L[left,right]+=rate
            L[right,left]+=rate; L[right,right]-=rate
    # Absorbing right endpoint, reflecting left endpoint.
    loss=2.0*D[-1]/h**2
    for sig in range(M): L[(n-1)*M+sig,(n-1)*M+sig]-=loss
    return L.tocsr(),n,loss

def initial_mass(h,n):
    centers=(np.arange(n)+0.5)*h
    k=int(np.searchsorted(centers,X0))
    p=np.zeros((n*M,M),float)
    if k==0: p[:M,:]=IM
    elif k==n: p[(n-1)*M:n*M,:]=IM
    else:
        wl=(centers[k]-X0)/h; wr=1.0-wl
        p[(k-1)*M:k*M,:]=wl*IM
        p[k*M:(k+1)*M,:]=wr*IM
    return p

def fv_fpt(h,times):
    L,n,loss=fv_generator(h)
    piC=ALPHA/(ALPHA+BETA); piO=BETA/(ALPHA+BETA)
    gatepi=np.ones(M)
    for sig,state in enumerate(STATES):
        for r,b in enumerate(state): gatepi[sig]*=piO[r] if b else piC[r]
    weight=np.tile(gatepi,n); sqrtw=np.sqrt(weight)
    Ldense=L.toarray()
    sym=(Ldense*sqrtw[None,:])/sqrtw[:,None]
    symerr=float(np.linalg.norm(sym-sym.T)/np.linalg.norm(sym))
    sym=0.5*(sym+sym.T)
    eigval,eigvec=eigh(sym,check_finite=False,driver='evd')
    p0=initial_mass(h,n)
    y0=p0/sqrtw[:,None]
    coeff=eigvec.T@y0
    rows=[]
    for t in times:
        y=eigvec@(np.exp(eigval*t)[:,None]*coeff)
        p=sqrtw[:,None]*y
        arr=p.reshape(n,M,M)
        survival=arr.sum(axis=(0,1))
        density=loss*arr[-1].sum(axis=0)
        rows.append({'time':t,'survival':survival,'cdf':1.0-survival,'density':density})
    return rows,{'weighted_symmetry_relative_residual':symerr,'minimum_eigenvalue':float(eigval.min()),'maximum_eigenvalue':float(eigval.max()),'generator_mass_residual':float(np.max(np.abs(np.asarray(L.sum(axis=0)).ravel())))}

def mean_fpt_limit():
    """Solve the inhomogeneous backward mean-FPT BVP at s=0."""
    rows=[]; rhs=[]
    def up(j,x):
        d=x-BOUNDS[j]
        return -(d*d)/(2.0*D[j])*ONE
    def dup(j,x):
        d=x-BOUNDS[j]
        return -d/D[j]*ONE
    _,V0=basis_matrices(0,BOUNDS[0],0.0)
    rows.extend(V0); rhs.extend((-dup(0,BOUNDS[0])).tolist())
    UN,_=basis_matrices(N,BOUNDS[-1],0.0)
    rows.extend(UN); rhs.extend((-up(N,BOUNDS[-1])).tolist())
    for r in range(N):
        a=BOUNDS[r+1]
        UL,VL=basis_matrices(r,a,0.0)
        UR,VR=basis_matrices(r+1,a,0.0)
        for sig,state in enumerate(STATES):
            e=np.zeros(M); e[sig]=1.0
            if state[r]==0:
                rows.append(e@VL); rhs.append(float(-e@dup(r,a)))
                rows.append(e@VR); rhs.append(float(-e@dup(r+1,a)))
            else:
                rows.append(e@(UL-UR)); rhs.append(float(e@(up(r+1,a)-up(r,a))))
                rows.append(e@(D[r]*VL-D[r+1]*VR))
                rhs.append(float(e@(D[r+1]*dup(r+1,a)-D[r]*dup(r,a))))
    A=np.vstack(rows); b=np.asarray(rhs,dtype=float)
    coeff=solve(A,b,assume_a='gen')
    U0,_=basis_matrices(0,X0,0.0)
    return np.real(U0@coeff+up(0,X0)),float(np.linalg.cond(A))

def fv_mean_fpt(h):
    L,n,loss=fv_generator(h)
    p0=initial_mass(h,n)
    integrated=spsolve(-L,p0)
    mean=np.ones(n*M)@integrated
    colsum=np.asarray(L.sum(axis=0)).ravel()
    expected=np.r_[np.zeros((n-1)*M),-np.full(M,loss)]
    return mean,{'absorbing_boundary_loss_rate':float(loss),
                 'generator_column_sum_identity_residual':float(np.max(np.abs(colsum-expected)))}

def main():
    t0=time.perf_counter()
    inv={}
    for eps in EPSILONS+[None]:
        label='limit' if eps is None else str(eps)
        inv[label]=[]
        for t in TIMES:
            inv[label].append({'time':t,'density':invert_transform(eps,t,max(DEGREES),'density'),
                               'cdf':invert_transform(eps,t,max(DEGREES),'cdf'),
                               'density_low_degree':invert_transform(eps,t,min(DEGREES),'density'),
                               'cdf_low_degree':invert_transform(eps,t,min(DEGREES),'cdf')})
    fv={str(h):fv_fpt(h,TIMES) for h in FV_MESHES}
    fv_rows={k:v[0] for k,v in fv.items()}
    fv_diag={k:v[1] for k,v in fv.items()}
    fv_means={str(h):fv_mean_fpt(h) for h in FV_MESHES}
    mean_limit,mean_limit_cond=mean_fpt_limit()
    finest=fv_rows[str(FV_MESHES[-1])]
    comparisons=[]
    for i,t in enumerate(TIMES):
        base=inv['limit'][i]
        f=finest[i]
        comps={'time':t}
        for label in ['limit','0.005','0.0025','0.00125']:
            v=inv[label][i]
            comps[f'{label}_density_relerr_vs_fv']=float(np.linalg.norm(v['density']-f['density'])/np.linalg.norm(f['density']))
            comps[f'{label}_cdf_relerr_vs_fv']=float(np.linalg.norm(v['cdf']-f['cdf'])/np.linalg.norm(f['cdf']))
            comps[f'{label}_talbot_density_degree_diff']=float(np.linalg.norm(v['density']-v['density_low_degree'])/np.linalg.norm(v['density']))
            comps[f'{label}_talbot_cdf_degree_diff']=float(np.linalg.norm(v['cdf']-v['cdf_low_degree'])/np.linalg.norm(v['cdf']))
        comps['cdf_monotonicity_min_increment']=float(np.min(inv['limit'][i]['cdf']-inv['limit'][i-1]['cdf'])) if i>0 else None
        comps['cdf_complement_error']=float(np.max(np.abs((1.0-base['cdf'])-f['survival'])))
        comparisons.append(comps)
    fv_ref=[]
    for h,rows in fv_rows.items():
        errs=[]
        for i in range(len(TIMES)):
            errs.append(float(np.linalg.norm(rows[i]['cdf']-finest[i]['cdf'])/np.linalg.norm(finest[i]['cdf'])))
        fv_ref.append({'h':float(h),'max_cdf_difference_from_finest':max(errs)})
    benchmark={'N':N,'bounds':BOUNDS.tolist(),'D':D.tolist(),'alpha':ALPHA.tolist(),'beta':BETA.tolist(),'x0':X0,'epsilon_values':EPSILONS,'times':TIMES,'talbot_degrees':DEGREES,'fv_meshes':FV_MESHES,'right_boundary':'absorbing','left_boundary':'reflecting','gate_order':[''.join('O' if b else 'C' for b in st) for st in STATES]}
    input_sha=hashlib.sha256(json.dumps(benchmark,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    cpu='unknown'
    try: cpu=next(x.split(':',1)[1].strip() for x in Path('/proc/cpuinfo').read_text().splitlines() if x.lower().startswith('model name'))
    except Exception: pass
    piC=ALPHA/(ALPHA+BETA); piO=BETA/(ALPHA+BETA)
    stationary_pi=[]
    for state in STATES:
        prob=1.0
        for r,b in enumerate(state): prob*=piO[r] if b else piC[r]
        stationary_pi.append(prob)
    stationary_pi=np.asarray(stationary_pi)
    mean_comparison=[]
    for h in FV_MESHES:
        fm,fd=fv_means[str(h)]
        mean_comparison.append({'h':float(h),'mean_by_initial_gate_state':fm.tolist(),
                                'relative_error_vs_continuum_mean':float(np.linalg.norm(fm-mean_limit)/np.linalg.norm(mean_limit)),
                                **fd})
    out={'benchmark':benchmark,'provenance':{'source_sha256':source_sha,'input_sha256':input_sha,'run_date':'2026-12-07','platform':platform.platform(),'architecture':platform.machine(),'cpu_model':cpu,'visible_cpu_count':os.cpu_count(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__},'comparison':comparisons,'finite_volume_refinement':fv_ref,'finite_volume_diagnostics':fv_diag,
           'mean_first_passage':{'gate_states':[''.join('O' if b else 'C' for b in st) for st in STATES],
             'continuum_mean_by_initial_gate_state':mean_limit.tolist(),'continuum_mean_bvp_condition_number':mean_limit_cond,
             'stationary_gate_weights':stationary_pi.tolist(),'stationary_initial_gate_mean':float(stationary_pi@mean_limit),
             'finite_volume_mesh_comparison':mean_comparison},'raw_values':{'laplace_inversion':{k:[{'time':x['time'],'density':x['density'].tolist(),'cdf':x['cdf'].tolist(),'density_low_degree':x['density_low_degree'].tolist(),'cdf_low_degree':x['cdf_low_degree'].tolist()} for x in v] for k,v in inv.items()},'finite_volume':{k:[{'time':x['time'],'density':x['density'].tolist(),'cdf':x['cdf'].tolist(),'survival':x['survival'].tolist()} for x in v] for k,v in fv_rows.items()}},'runtime_seconds':time.perf_counter()-t0,'status':'N3_FIRST_PASSAGE_LAPLACE_INVERSION_VS_INDEPENDENT_FV_SEMIGROUP'}
    Path('/mnt/data/n3_first_passage_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'comparison':comparisons,'finite_volume_refinement':fv_ref,'mean_first_passage':out['mean_first_passage'],'runtime_seconds':out['runtime_seconds'],'source_sha256':source_sha},indent=2))

if __name__=='__main__': main()
