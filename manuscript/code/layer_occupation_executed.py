import json, hashlib, platform, sys, time, resource
from itertools import product
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eig, lu_factor, lu_solve
from scipy.sparse import lil_matrix, csc_matrix, eye, kron
from scipy.sparse.linalg import splu
from scipy.integrate import quad

MODELS = {
    2: dict(kC=1.5,kO=1.8,tauC=0.8,tauO=1.1,D=[0.7,1.2,0.5],s=0.7,age_bins=[4,6],cutoff_multiple=10.0,epsfrac=0.01,cells=8,x0frac=0.31),
    3: dict(kC=1.4,kO=1.8,tauC=0.8,tauO=1.05,D=[0.7,1.2,0.5,1.0],s=0.8,age_bins=[2,3],cutoff_multiple=8.0,epsfrac=0.01,cells=8,x0frac=0.31),
}

def age_gate(na, par):
    da=par['cutoff']/na
    Q=np.zeros((2*na,2*na))
    for g,(k,tau) in enumerate([(par['kC'],par['tauC']),(par['kO'],par['tauO'])]):
        for i in range(na):
            idx=g*na+i
            age=(i+0.5)*da
            if i<na-1: Q[idx,idx+1]+=1.0/da
            h=k*age**(k-1)/(tau**k)
            Q[idx,(1-g)*na]+=h
            Q[idx,idx]-=h+(1.0/da if i<na-1 else 0.0)
    return Q.T,da

def gate_stationary(q):
    A=q.copy(); b=np.zeros(q.shape[0]); A[-1,:]=1.0; b[-1]=1.0
    p=np.linalg.solve(A,b)
    if p.sum()<0: p=-p
    p=p/p.sum()
    return p

def matrix_function(zfun, q, N, s):
    vals,V=eig(q); W=np.linalg.inv(V); d=len(vals)
    eigsum=np.zeros((d,)*N,dtype=complex)
    for r in range(N):
        shape=[1]*N; shape[r]=d
        eigsum += vals.reshape(shape)
    f=zfun(s-eigsum)
    letters='abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
    row=letters[:N]; mode=letters[N:2*N]; col=letters[2*N:3*N]
    terms=[]; args=[]
    for r in range(N): terms.append(row[r]+mode[r]); args.append(V)
    terms.append(''.join(mode)); args.append(f)
    for r in range(N): terms.append(mode[r]+col[r]); args.append(W)
    expr=','.join(terms)+'->'+row+col
    out=np.einsum(expr,*args,optimize=True).reshape(d**N,d**N)
    return np.real_if_close(out,tol=1000).real, float(np.linalg.cond(V))

def scalar_green(j,x,y,z,bounds,D):
    lo,hi=bounds[j],bounds[j+1]; L=hi-lo; k=np.sqrt(z/D[j]); xl,xr=min(x,y),max(x,y)
    if j==0: return np.cosh(k*(xl-lo))*np.sinh(k*(hi-xr))/(D[j]*k*np.cosh(k*L))
    if j==len(D)-1: return np.sinh(k*(xl-lo))*np.cosh(k*(hi-xr))/(D[j]*k*np.cosh(k*L))
    return np.sinh(k*(xl-lo))*np.sinh(k*(hi-xr))/(D[j]*k*np.sinh(k*L))

def scalar_green_integral(j,y,z,bounds,D):
    lo,hi=bounds[j],bounds[j+1]; L=hi-lo; Dv=D[j]
    k=np.sqrt(z/Dv); u=y-lo; v=hi-y
    if j==0:
        num=np.sinh(k*u)*np.sinh(k*v)+np.cosh(k*u)*(np.cosh(k*v)-1.0)
        den=Dv*k*k*np.cosh(k*L)
    elif j==len(D)-1:
        num=(np.cosh(k*u)-1.0)*np.cosh(k*v)+np.sinh(k*u)*np.sinh(k*v)
        den=Dv*k*k*np.cosh(k*L)
    else:
        num=(np.cosh(k*u)-1.0)*np.sinh(k*v)+np.sinh(k*u)*(np.cosh(k*v)-1.0)
        den=Dv*k*k*np.sinh(k*L)
    return num/den

def scalar_fpt(j,r,y,z,bounds,D):
    lo,hi=bounds[j],bounds[j+1]; L=hi-lo; k=np.sqrt(z/D[j])
    if j==0 and r==0: return np.cosh(k*(y-lo))/np.cosh(k*L)
    if j==len(D)-1 and r==len(D)-2: return np.cosh(k*(hi-y))/np.cosh(k*L)
    if r==j-1: return np.sinh(k*(hi-y))/np.sinh(k*L)
    if r==j: return np.sinh(k*(y-lo))/np.sinh(k*L)
    raise ValueError((j,r))

def build_context(N,na,par):
    D=np.asarray(par['D'],float); bounds=np.linspace(0.0,1.0,N+2); s=par['s']
    cutoff=par['cutoff_multiple']*max(par['tauC'],par['tauO'])
    q,da=age_gate(na,{**par,'cutoff':cutoff}); d0=q.shape[0]; d=d0**N
    qjoint=np.zeros((1,1))
    for r in range(N): qjoint=np.kron(qjoint,np.eye(d0))+np.kron(np.eye(qjoint.shape[0]),q)
    states=list(product(range(d0),repeat=N))
    p=gate_stationary(q)
    rho=p.copy()
    for _ in range(N-1): rho=np.kron(rho,p)
    rho=rho/rho.sum()
    pm=[D[r]/(D[r]+D[r+1]) for r in range(N)]; pp=[1-v for v in pm]
    pc=[]; po=[]
    for r in range(N):
        mask=np.array([1.0 if st[r]//na==0 else 0.0 for st in states])
        pc.append(np.diag(mask)); po.append(np.eye(d)-np.diag(mask))
    x0=bounds[0]+par['x0frac']*(bounds[1]-bounds[0])
    eps=par['epsfrac']*(bounds[1]-bounds[0])
    return dict(N=N,na=na,D=D,bounds=bounds,s=s,cutoff=cutoff,q=q,qjoint=qjoint,d0=d0,d=d,states=states,p=p,rho=rho,pm=pm,pp=pp,pc=pc,po=po,x0=x0,eps=eps,da=da)

def renewal_layer_occupations(ctx):
    N=ctx['N']; d=ctx['d']; D=ctx['D']; bounds=ctx['bounds']; s=ctx['s']; q=ctx['q']
    ns=2*N; src=[]
    for r in range(N): src.extend([(r,bounds[r+1]-ctx['eps']),(r+1,bounds[r+1]+ctx['eps'])])
    cache={}; maxcond=0.0
    def mf(kind,j,y,r=None):
        nonlocal maxcond
        key=(kind,j,round(y,14),r)
        if key not in cache:
            if kind=='F': zfun=lambda z:scalar_fpt(j,r,y,z,bounds,D)
            elif kind=='GI': zfun=lambda z:scalar_green_integral(j,y,z,bounds,D)
            else: raise ValueError(kind)
            cache[key],cond=matrix_function(zfun,q,N,s); maxcond=max(maxcond,cond)
        return cache[key]
    H=np.zeros((ns*d,ns*d),float)
    for i,(j,y) in enumerate(src):
        row=slice(i*d,(i+1)*d); H[row,row]=np.eye(d)
        neigh=[]
        if j>0: neigh.append((j,'+',j-1))
        if j<N: neigh.append((j,'-',j))
        for layer,side,r in neigh:
            F=mf('F',layer,y,r)
            L=((ctx['pc'][r] if side=='-' else np.zeros((d,d)))+ctx['pm'][r]*ctx['po'][r])@F
            U=((ctx['pc'][r] if side=='+' else np.zeros((d,d)))+ctx['pp'][r]*ctx['po'][r])@F
            H[row,slice(2*r*d,(2*r+1)*d)]-=L.T
            H[row,slice((2*r+1)*d,(2*r+2)*d)]-=U.T
    lu,piv=lu_factor(H)
    layer_mats=[]; residuals=[]
    for k in range(N+1):
        B=np.zeros((ns*d,d),float)
        for i,(layer,y) in enumerate(src):
            if layer==k: B[i*d:(i+1)*d,:]=mf('GI',layer,y).T
        X=lu_solve((lu,piv),B)
        residuals.append(float(np.linalg.norm(H@X-B)/max(np.linalg.norm(B),1e-300)))
        U=[X[i*d:(i+1)*d].T for i in range(ns)]
        Bs={}
        for r in range(N):
            Ubar=ctx['pm'][r]*U[2*r]+ctx['pp'][r]*U[2*r+1]
            Bs[(r,'-')]=U[2*r]@ctx['pc'][r]+Ubar@ctx['po'][r]
            Bs[(r,'+')]=U[2*r+1]@ctx['pc'][r]+Ubar@ctx['po'][r]
        M=np.zeros((d,d),float)
        if k==0: M+=mf('GI',0,ctx['x0'])
        M+=Bs[(0,'-')]@mf('F',0,ctx['x0'],0)
        layer_mats.append(M)
    one=np.ones(d)
    values=[float(one@M@ctx['rho']) for M in layer_mats]
    rowmass=one@np.sum(layer_mats,axis=0)
    mass_error=float(np.max(np.abs(rowmass-one/s)))
    return values,dict(layer_matrices=layer_mats,source_residual_max=max(residuals),mass_row_error=mass_error,min_entry=float(min(M.min() for M in layer_mats)),factor_dim=ns*d,cache_entries=len(cache),max_gate_eig_condition=maxcond)

def direct_fv_layer_occupations(ctx,cells):
    N=ctx['N']; d=ctx['d']; d0=ctx['d0']; D=ctx['D']; s=ctx['s']; states=ctx['states']; qjoint=ctx['qjoint']; bounds=ctx['bounds']
    nx=(N+1)*cells; h=1.0/nx; centers=(np.arange(nx)+0.5)*h; layers=np.repeat(np.arange(N+1),cells)
    A=lil_matrix((nx*d,nx*d),dtype=float)
    for ix in range(nx): A[ix*d:(ix+1)*d,ix*d:(ix+1)*d]+=qjoint
    for ix in range(nx-1):
        jl,jr=layers[ix],layers[ix+1]
        for sig,st in enumerate(states):
            if jl!=jr and st[jl]//ctx['na']==0: continue
            if jl==jr: conduct=D[jl]/h
            else: conduct=1.0/(h/(2*D[jl])+h/(2*D[jr]))
            rate=conduct/h; a=ix*d+sig; b=(ix+1)*d+sig
            A[a,a]-=rate; A[a,b]+=rate; A[b,a]+=rate; A[b,b]-=rate
    mat=(s*eye(nx*d,format='csc')-A.tocsc()); lu=splu(mat)
    ix0=int(np.argmin(np.abs(centers-ctx['x0'])))
    rhs=np.zeros((nx*d,d),float); rhs[ix0*d:(ix0+1)*d,:]=np.eye(d)/h
    sol=lu.solve(rhs)
    layer_mats=[]
    for k in range(N+1):
        M=np.zeros((d,d),float)
        for ix in range(k*cells,(k+1)*cells): M+=h*sol[ix*d:(ix+1)*d,:]
        layer_mats.append(M)
    one=np.ones(d)
    values=[float(one@M@ctx['rho']) for M in layer_mats]
    rowmass=one@np.sum(layer_mats,axis=0)
    mass_error=float(np.max(np.abs(rowmass-one/s)))
    return values,dict(layer_matrices=layer_mats,mass_row_error=mass_error,min_entry=float(min(M.min() for M in layer_mats)),unknowns=nx*d,nnz=int(A.nnz),lu_nnz=int(lu.L.nnz+lu.U.nnz))

def validate_integral_kernel(ctx):
    D=ctx['D']; b=ctx['bounds']; N=ctx['N']; z=1.7+0.3j; errs=[]
    for j in range(N+1):
        y=b[j]+0.37*(b[j+1]-b[j])
        exact=scalar_green_integral(j,y,z,b,D)
        real=quad(lambda x:scalar_green(j,x,y,z,b,D).real,b[j],b[j+1],epsabs=1e-11)[0]
        imag=quad(lambda x:scalar_green(j,x,y,z,b,D).imag,b[j],b[j+1],epsabs=1e-11)[0]
        numeric=real+1j*imag
        errs.append(abs(exact-numeric)/max(abs(numeric),1e-300))
    return max(errs)

def run_case(N,na,initial_mode):
    par=MODELS[N]; ctx=build_context(N,na,par)
    if initial_mode=='original_N2':
        if N!=2: raise ValueError
        rho=np.zeros(ctx['d']); d0=ctx['d0']; na=ctx['na']
        idx=((1*na+0)*d0+(0*na+0)); rho[idx]=1.0; ctx['rho']=rho
    tr=time.perf_counter(); ren,ri=renewal_layer_occupations(ctx); t_ren=time.perf_counter()-tr
    td=time.perf_counter(); fv,fi=direct_fv_layer_occupations(ctx,par['cells']); t_fv=time.perf_counter()-td
    diffs=[abs(a-b)/max(abs(b),1e-300) for a,b in zip(ren,fv)]
    return dict(N=N,age_bins_per_state=na,initial_mode=initial_mode,s=par['s'],x0=ctx['x0'],epsilon=ctx['eps'],age_cutoff=ctx['cutoff'],stationary_single_gate_age_distribution=build_context(N,na,par)['p'].tolist(),initial_joint_rho=ctx['rho'].tolist(),renewal_layer_occupation_laplace=ren,direct_fv_layer_occupation_laplace=fv,relative_layer_differences=diffs,renewal_sum=sum(ren),direct_fv_sum=sum(fv),theory_sum=1/par['s'],renewal_mass_row_error=ri['mass_row_error'],direct_fv_mass_row_error=fi['mass_row_error'],renewal_source_residual=ri['source_residual_max'],renewal_min_layer_matrix_entry=ri['min_entry'],direct_fv_min_layer_matrix_entry=fi['min_entry'],renewal_source_factor_dimension=ri['factor_dim'],direct_fv_unknowns=fi['unknowns'],direct_fv_nnz=fi['nnz'],direct_fv_lu_nnz=fi['lu_nnz'],renewal_seconds=t_ren,direct_fv_seconds=t_fv,renewal_metadata={k:v for k,v in ri.items() if k!='layer_matrices'},direct_fv_metadata={k:v for k,v in fi.items() if k!='layer_matrices'})

def main():
    results=[]
    for N in [2,3]:
        for na in MODELS[N]['age_bins']:
            results.append(run_case(N,na,'stationary_gate_age'))
        if N==2: results.append(run_case(2,6,'original_N2'))
    checks={}
    for N in [2,3]:
        ctx=build_context(N,MODELS[N]['age_bins'][-1],MODELS[N]); checks[str(N)]=validate_integral_kernel(ctx)
    means={}
    for N,p in MODELS.items():
        muC=p['tauC']*scipy.special.gamma(1+1/p['kC']); muO=p['tauO']*scipy.special.gamma(1+1/p['kO'])
        ell=1/(N+1); means[str(N)]={'muC':float(muC),'muO':float(muO),'Theta_C_by_layer':[float(muC*D/ell**2) for D in p['D']],'Theta_O_by_layer':[float(muO*D/ell**2) for D in p['D']]}
    out={'task':'Layer-integrated Laplace occupation from the existing finite-offset Renewal source system','method':'Integrated Green RHS; one common source factorization and N+1 integrated RHS; contract full layer resolvent with stationary discrete Weibull age distribution (plus original N2 initial state check)','results':results,'integrated_green_formula_validation_max_relative_error':checks,'gate_diffusion_timescale_ratios':means,'environment':{'platform':platform.platform(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'cpu_count':__import__('os').cpu_count()}}
    output_dir=Path(__file__).resolve().parent/'outputs'
    output_dir.mkdir(parents=True,exist_ok=True)
    path=output_dir/'layer_occupation_results.json'; path.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
