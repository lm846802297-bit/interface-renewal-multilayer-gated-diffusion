#!/usr/bin/env python3
import json, hashlib, platform, sys, time, os
from pathlib import Path
from itertools import product
import numpy as np
import scipy
from scipy.linalg import eig, lu_factor, lu_solve, solve
from scipy.sparse import lil_matrix, eye, kron, csc_matrix
from scipy.sparse.linalg import expm_multiply

MODELS = {
    2: dict(kC=1.5,kO=1.8,tauC=0.8,tauO=1.1,D=[0.7,1.2,0.5],s=0.7,age_bins=[4,6],cutoff_multiple=10.0,x0frac=0.31),
    3: dict(kC=1.4,kO=1.8,tauC=0.8,tauO=1.05,D=[0.7,1.2,0.5,1.0],s=0.8,age_bins=[2,3],cutoff_multiple=8.0,x0frac=0.31),
}
TIMES = np.array([0.1,0.25,0.5,1.0,2.0,4.0,8.0,12.0])


def age_gate(na, par):
    cutoff=par['cutoff_multiple']*max(par['tauC'],par['tauO'])
    da=cutoff/na
    Q=np.zeros((2*na,2*na),float)
    for g,(k,tau) in enumerate([(par['kC'],par['tauC']),(par['kO'],par['tauO'])]):
        for i in range(na):
            idx=g*na+i
            age=(i+0.5)*da
            if i<na-1: Q[idx,idx+1]+=1.0/da
            h=k*age**(k-1)/(tau**k)
            Q[idx,(1-g)*na]+=h
            Q[idx,idx]-=h+(1.0/da if i<na-1 else 0.0)
    return Q.T,da,cutoff


def gate_stationary(q):
    A=q.copy(); b=np.zeros(q.shape[0]); A[-1,:]=1.0; b[-1]=1.0
    p=np.linalg.solve(A,b)
    if p.sum()<0: p=-p
    p=p/p.sum()
    return p


def tensor_matrix_function(zfun, eigdata, N, s):
    vals,V,W=eigdata
    d0=len(vals); d=d0**N
    eigsum=np.zeros((d0,)*N,dtype=complex)
    for r in range(N):
        shape=[1]*N; shape[r]=d0
        eigsum += vals.reshape(shape)
    f=zfun(s-eigsum)
    letters='abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
    row=letters[:N]; mode=letters[N:2*N]; col=letters[2*N:3*N]
    terms=[]; args=[]
    for r in range(N): terms.append(row[r]+mode[r]); args.append(V)
    terms.append(''.join(mode)); args.append(f)
    for r in range(N): terms.append(mode[r]+col[r]); args.append(W)
    expr=','.join(terms)+'->'+row+col
    out=np.einsum(expr,*args,optimize=True).reshape(d,d)
    return out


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


def build_context(N,na):
    par=MODELS[N]; D=np.asarray(par['D'],float); bounds=np.linspace(0.0,1.0,N+2)
    q,da,cutoff=age_gate(na,par); d0=q.shape[0]; d=d0**N
    vals,V=eig(q); W=np.linalg.inv(V)
    eigdata=(vals,V,W)
    cond=float(np.linalg.cond(V))
    qjoint=csc_matrix(q)
    for _ in range(N-1):
        qjoint=kron(qjoint,eye(d0,format='csc'))+kron(eye(qjoint.shape[0],format='csc'),csc_matrix(q))
    p=gate_stationary(q)
    rho_stat=p.copy()
    for _ in range(N-1): rho_stat=np.kron(rho_stat,p)
    rho_stat=rho_stat/rho_stat.sum()
    states=list(product(range(d0),repeat=N))
    configs=list(product([0,1],repeat=N))
    rhos=[]; labels=[]
    rhos.append(rho_stat); labels.append('stationary_age_product')
    for bits in configs:
        ix=np.ravel_multi_index(tuple(b*na for b in bits),(d0,)*N)
        rho=np.zeros(d); rho[ix]=1.0
        rhos.append(rho); labels.append(''.join('O' if b else 'C' for b in bits)+'_age_bin_0')
    rhos=np.column_stack(rhos)
    pm=np.array([D[r]/(D[r]+D[r+1]) for r in range(N)])
    pp=1.0-pm
    pc=[]; po=[]
    for r in range(N):
        mask=np.array([1.0 if st[r]//na==0 else 0.0 for st in states])
        pc.append(np.diag(mask)); po.append(np.diag(1.0-mask))
    x0=bounds[0]+par['x0frac']*(bounds[1]-bounds[0])
    ell=1.0/(N+1)
    eps=0.01*ell
    return dict(N=N,na=na,D=D,bounds=bounds,q=q,qjoint=qjoint,d0=d0,d=d,eigdata=eigdata,eigvec_condition=cond,states=states,pm=pm,pp=pp,pc=pc,po=po,rhos=rhos,labels=labels,x0=x0,ell=ell,eps=eps,da=da,age_cutoff=cutoff)


def block_tridiagonal_solve(H, rhs, N, d):
    bsz=2*d
    A=[]; L=[]; U=[]
    for i in range(N):
        si=slice(i*bsz,(i+1)*bsz)
        A.append(H[si,si].copy())
        if i>0:
            sj=slice((i-1)*bsz,i*bsz); L.append(H[si,sj].copy())
        if i<N-1:
            sj=slice((i+1)*bsz,(i+2)*bsz); U.append(H[si,sj].copy())
    rhs_blocks=[rhs[i*bsz:(i+1)*bsz].copy() for i in range(N)]
    Dtilde=[A[0]]; gtilde=[rhs_blocks[0]]
    for i in range(1,N):
        M=solve(Dtilde[i-1].T,L[i-1].T,assume_a='gen',check_finite=False).T
        Dtilde.append(A[i]-M@U[i-1])
        gtilde.append(rhs_blocks[i]-M@gtilde[i-1])
    xblocks=[None]*N
    xblocks[-1]=solve(Dtilde[-1],gtilde[-1],assume_a='gen',check_finite=False)
    for i in range(N-2,-1,-1):
        xblocks[i]=solve(Dtilde[i],gtilde[i]-U[i]@xblocks[i+1],assume_a='gen',check_finite=False)
    return np.vstack(xblocks)


def renewal_laplace(ctx,s,diagnostics=False):
    N=ctx['N']; d=ctx['d']; D=ctx['D']; bounds=ctx['bounds']; ns=2*N
    src=[]
    for r in range(N): src.extend([(r,bounds[r+1]-ctx['eps']),(r+1,bounds[r+1]+ctx['eps'])])
    cache={}
    def mf(kind,j,y,r=None):
        key=(kind,j,round(float(y),14),r)
        if key not in cache:
            if kind=='F': zfun=lambda z:scalar_fpt(j,r,y,z,bounds,D)
            elif kind=='GI': zfun=lambda z:scalar_green_integral(j,y,z,bounds,D)
            else: raise ValueError(kind)
            cache[key]=tensor_matrix_function(zfun,ctx['eigdata'],N,s)
        return cache[key]
    H=np.zeros((ns*d,ns*d),dtype=complex)
    one=np.ones(d)
    for i,(j,y) in enumerate(src):
        row=slice(i*d,(i+1)*d)
        H[row,row]=np.eye(d)
        neigh=[]
        if j>0: neigh.append((j,'+',j-1))
        if j<N: neigh.append((j,'-',j))
        for layer,side,r in neigh:
            F=mf('F',layer,y,r)
            L=((ctx['pc'][r] if side=='-' else np.zeros((d,d)))+ctx['pm'][r]*ctx['po'][r])@F
            U=((ctx['pc'][r] if side=='+' else np.zeros((d,d)))+ctx['pp'][r]*ctx['po'][r])@F
            H[row,slice(2*r*d,(2*r+1)*d)]-=L.T
            H[row,slice((2*r+1)*d,(2*r+2)*d)]-=U.T
    rhs=np.zeros((ns*d,N+1),dtype=complex)
    for i,(layer,y) in enumerate(src):
        rhs[i*d:(i+1)*d,layer]=mf('GI',layer,y).T@one
    Y=block_tridiagonal_solve(H,rhs,N,d)
    F0=mf('F',0,ctx['x0'],0)
    GI0=mf('GI',0,ctx['x0'])
    rhos=ctx['rhos']
    out=np.zeros((N+1,rhos.shape[1]),dtype=complex)
    for c in range(rhos.shape[1]):
        rho=rhos[:,c]
        amin=(ctx['pc'][0]+ctx['pm'][0]*ctx['po'][0])@F0@rho
        aplus=ctx['pp'][0]*ctx['po'][0]@F0@rho
        for k in range(N+1):
            ym=Y[0*d:1*d,k]
            yp=Y[1*d:2*d,k]
            val=np.dot(amin,ym)+np.dot(aplus,yp)
            if k==0: val += one@GI0@rho
            out[k,c]=val
    if diagnostics:
        res=np.linalg.norm(H@Y-rhs)/max(np.linalg.norm(rhs),1e-300)
        return out,dict(source_residual=float(res),factor_dimension=ns*d,cache_entries=len(cache))
    return out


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


def invert_renewal(ctx,t,degree):
    ps,gs,factor=talbot_nodes_weights(t,degree)
    accum=np.zeros((ctx['N']+1,ctx['rhos'].shape[1]),dtype=complex)
    for p,g in zip(ps,gs):
        ph=renewal_laplace(ctx,p)
        accum+=g*ph
    return factor*np.real(accum)


def build_fv_generator(ctx,cells_per_layer):
    N=ctx['N']; d=ctx['d']; D=ctx['D']; na=ctx['na']; d0=ctx['d0']
    nx=(N+1)*cells_per_layer; ell=ctx['ell']; dx=ell/cells_per_layer
    layers=np.repeat(np.arange(N+1),cells_per_layer)
    A=kron(eye(nx,format='csc'),ctx['qjoint'],format='csc')
    A=A.tolil()
    for ix in range(nx-1):
        jl,jr=layers[ix],layers[ix+1]
        if jl==jr:
            rate=D[jl]/dx**2
        else:
            conduct=1.0/(dx/(2.0*D[jl])+dx/(2.0*D[jr]))
            rate=conduct/dx
        if jl==jr:
            sigs=range(d)
        else:
            r=jl
            sigs=[sig for sig,st in enumerate(ctx['states']) if st[r]//na==1]
        for sig in sigs:
            left=ix*d+sig; right=(ix+1)*d+sig
            A[right,left]+=rate; A[left,left]-=rate
            A[left,right]+=rate; A[right,right]-=rate
    return A.tocsc(),nx,layers,dx


def fv_time_curves(ctx,cells_per_layer,times):
    A,nx,layers,dx=build_fv_generator(ctx,cells_per_layer)
    N=ctx['N']; d=ctx['d']; ninit=ctx['rhos'].shape[1]
    centers=(np.arange(nx)+0.5)*dx
    x0=ctx['x0']
    hi=int(np.searchsorted(centers,x0))
    if hi<=0: spatial_weights=[(0,1.0)]
    elif hi>=nx: spatial_weights=[(nx-1,1.0)]
    else:
        lo=hi-1; wr=(x0-centers[lo])/(centers[hi]-centers[lo]); spatial_weights=[(lo,1.0-wr),(hi,wr)]
    p0=np.zeros((nx*d,ninit),float)
    for ix,w in spatial_weights: p0[ix*d:(ix+1)*d,:]+=w*ctx['rhos']
    curves=[]
    for t in times:
        if t==0:
            state=p0.copy()
        else:
            state=expm_multiply(A*t,p0,traceA=None)
        arr=state.reshape(nx,d,ninit)
        vals=np.zeros((N+1,ninit),float)
        for j in range(N+1):
            vals[j]=arr[layers==j].sum(axis=(0,1))
        curves.append(vals)
    return np.array(curves),dict(nx=nx,dx=dx,unknowns=nx*d,nnz=A.nnz,initial_spatial_weights=spatial_weights)


def run_case(N,na):
    t0=time.time(); ctx=build_context(N,na)
    ctx_fv=dict(ctx); ctx_fv['rhos']=ctx['rhos'][:,:1]; ctx_fv['labels']=ctx['labels'][:1]
    fv4,fv4meta=fv_time_curves(ctx_fv,4,np.r_[0.0,TIMES])
    fv8,fv8meta=fv_time_curves(ctx_fv,8,np.r_[0.0,TIMES])
    talbot16=np.array([invert_renewal(ctx,float(t),16) for t in TIMES])
    test_times=[0.25,1.0,4.0,12.0]
    talbot12={str(t):invert_renewal(ctx,t,12) for t in test_times}
    ctx_eps=dict(ctx); ctx_eps['eps']=0.005*ctx['ell']
    eps005={str(t):invert_renewal(ctx_eps,t,12) for t in [0.5,2.0,8.0]}
    fv4t=fv4[1:]; fv8t=fv8[1:]
    degdiff={}
    for k,v in talbot12.items():
        idx=int(np.where(np.isclose(TIMES,float(k)))[0][0])
        degdiff[k]=(np.linalg.norm(v-talbot16[idx],axis=0)/np.maximum(np.linalg.norm(talbot16[idx],axis=0),1e-300)).tolist()
    spatial_diff=(np.linalg.norm(fv4t[:,:,0]-fv8t[:,:,0],axis=1)/np.maximum(np.linalg.norm(fv8t[:,:,0],axis=1),1e-300)).tolist()
    ph,diag=renewal_laplace(ctx,0.8+0.2j,True)
    mass_identity=float(np.max(np.abs(ph.sum(axis=0)-1.0/(0.8+0.2j))))
    return dict(N=N,age_bins_per_gate_state=na,labels=ctx['labels'],times=TIMES.tolist(),
                renewal_talbot16=talbot16.tolist(),renewal_talbot12_selected={k:v.tolist() for k,v in talbot12.items()},
                renewal_epsilon005_selected={k:v.tolist() for k,v in eps005.items()},
                direct_fv_cells4_stationary=fv4t[:,:,0].tolist(),direct_fv_cells8_stationary=fv8t[:,:,0].tolist(),
                talbot16_sum_error=float(np.max(np.abs(talbot16.sum(axis=1)-1.0))),
                talbot16_min=float(talbot16.min()),fv4_sum_error=float(np.max(np.abs(fv4t.sum(axis=1)-1.0))),
                fv8_sum_error=float(np.max(np.abs(fv8t.sum(axis=1)-1.0))),fv4_min=float(fv4t.min()),fv8_min=float(fv8t.min()),
                talbot_degree12_vs16_relative_difference=degdiff,spatial_grid4_vs8_relative_difference=spatial_diff,
                source_residual_at_complex_s=diag['source_residual'],mass_identity_error_at_complex_s=mass_identity,
                factor_dimension=diag['factor_dimension'],cache_entries=diag['cache_entries'],
                age_grid_eig_condition=ctx['eigvec_condition'],age_cutoff=ctx['age_cutoff'],age_bin_width=ctx['da'],
                epsilon=ctx['eps'],epsilon005=ctx_eps['eps'],x0=ctx['x0'],ell=ctx['ell'],
                fv4_metadata=fv4meta,fv8_metadata=fv8meta,runtime_seconds=time.time()-t0)

def main():
    allres=[]
    for N in (2,3):
        for na in MODELS[N]['age_bins']:
            print(f'START N={N} age_bins={na}',flush=True)
            r=run_case(N,na)
            allres.append(r)
            print(f'DONE N={N} age_bins={na} runtime={r["runtime_seconds"]:.2f}s min={r["talbot16_min"]:.3e} masserr={r["talbot16_sum_error"]:.3e} talbotdiff={max(max(v) for v in r["talbot_degree12_vs16_relative_difference"].values()):.3e}',flush=True)
            out={'task':'Time-domain layer occupation from inverse Laplace transform of layer-integrated Renewal resolvent','results':allres,'environment':{'platform':platform.platform(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'cpu_count':os.cpu_count()}}
            output_dir=Path(__file__).resolve().parent/'outputs'
            output_dir.mkdir(parents=True,exist_ok=True)
            (output_dir/'layer_time_domain_results_partial.json').write_text(json.dumps(out,indent=2)+'\n')
    out={'task':'Time-domain layer occupation from inverse Laplace transform of layer-integrated Renewal resolvent','method':'Fixed Talbot degree-16 inversion of the layer-integrated Renewal resolvent; degree-12 contour-order check; independent direct space-age finite-volume semigroup; block-tridiagonal source solve with N+1 contracted right-hand sides','results':allres,'environment':{'platform':platform.platform(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'cpu_count':os.cpu_count()}}
    output_dir=Path(__file__).resolve().parent/'outputs'
    output_dir.mkdir(parents=True,exist_ok=True)
    p=output_dir/'layer_time_domain_results.json'; p.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'result_path':str(p),'cases':[{'N':r['N'],'age_bins_per_gate_state':r['age_bins_per_gate_state'],'runtime_seconds':r['runtime_seconds'],'talbot16_min':r['talbot16_min'],'talbot16_sum_error':r['talbot16_sum_error'],'talbot_degree12_vs16_relative_difference':r['talbot_degree12_vs16_relative_difference'],'spatial_grid4_vs8_relative_difference':r['spatial_grid4_vs8_relative_difference'],'source_residual_at_complex_s':r['source_residual_at_complex_s'],'mass_identity_error_at_complex_s':r['mass_identity_error_at_complex_s']} for r in allres]},indent=2))

if __name__=='__main__': main()
