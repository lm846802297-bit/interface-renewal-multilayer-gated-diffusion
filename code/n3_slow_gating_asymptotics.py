#!/usr/bin/env python3
"""Reproducible N=3 slow-gating averaging and first-passage validation."""
from __future__ import annotations
import hashlib,json,os,platform,sys,time
from itertools import product
from pathlib import Path
import numpy as np, scipy
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply,spsolve

T0=time.perf_counter(); N=3; M=8
A=np.array([0.,.25,.5,.75,1.]); D=np.array([.7,1.2,.5,1.])
al=np.array([1.3,.6,.9]); be=np.array([.8,1.1,.4]); x0=.1325
states=list(product([0,1],repeat=N)); names=[''.join('O' if b else 'C' for b in s) for s in states]
si={s:i for i,s in enumerate(states)}; I2=np.eye(2); Q=np.zeros((M,M))
for r in range(N):
 q=np.array([[-be[r],al[r]],[be[r],-al[r]]]); z=np.array([[1.]])
 for k in range(N): z=np.kron(z,q if k==r else I2)
 Q+=z

def components(sig):
 cuts=[0]+[r+1 for r,b in enumerate(sig) if b==0]+[N+1]
 return [(A[cuts[j]],A[cuts[j+1]],cuts[j+1]) for j in range(len(cuts)-1)]

# Reduced transient states: (gate state, right boundary of a non-rightmost component).
red=[]
for i,sig in enumerate(states):
 for r,b in enumerate(sig):
  if b==0: red.append((i,r))
ridx={v:i for i,v in enumerate(red)}; nr=len(red)
R=np.zeros((nr,nr)); absorb=np.zeros(nr)
for col,(i,r0) in enumerate(red):
 sig=states[i]; r=r0+1
 q=max([k+1 for k in range(r0) if sig[k]==0],default=0)
 oldL,oldR=A[q],A[r]; oldlen=oldR-oldL; total=0.
 for k in range(N):
  rate=be[k] if sig[k]==0 else al[k]; sn=list(sig); sn[k]=1-sn[k]; j=si[tuple(sn)]
  for comp_idx,(left,right,right_gate) in enumerate(components(sn)):
   overlap=max(0.,min(oldR,right)-max(oldL,left))
   if overlap==0: continue
   flow=rate*overlap/oldlen
   if comp_idx==len(components(sn))-1: absorb[col]+=flow
   else: R[ridx[(j,right_gate-1)],col]+=flow
  total+=rate
 R[col,col]-=total
bal=float(np.max(np.abs(np.ones(nr)@R+absorb)))
mu=np.linalg.solve(-R.T,np.ones(nr)); eig=np.linalg.eigvals(R); gap=float(-max(eig.real))
mu_gate={}
for i,sig in enumerate(states):
 if all(sig): mu_gate[names[i]]=0.
 else:
  first=next(k for k,b in enumerate(sig) if b==0); mu_gate[names[i]]=float(mu[ridx[(i,first)]])

taus=[.1,.5,1.,2.,4.,8.]; red_cdf={}
for i,sig in enumerate(states):
 if all(sig): red_cdf[names[i]]=[1.]*len(taus)
 else:
  first=next(k for k,b in enumerate(sig) if b==0); p=np.zeros(nr);p[ridx[(i,first)]]=1.
  red_cdf[names[i]]=[float(1-np.ones(nr)@expm(R*t)@p) for t in taus]
pi=np.array([np.prod([be[r]/(al[r]+be[r]) if b else al[r]/(al[r]+be[r]) for r,b in enumerate(s)]) for s in states])
pstat=np.zeros(nr); atom=float(pi[-1])
for i,sig in enumerate(states):
 if not all(sig):
  first=next(k for k,b in enumerate(sig) if b==0);pstat[ridx[(i,first)]]+=pi[i]
def statcdf(t): return float(1-np.ones(nr)@expm(R*t)@pstat)
stat_cdf=[{'tau':t,'cdf':statcdf(t)} for t in taus]
stat_q={str(q):float(brentq(lambda t:statcdf(t)-q,1e-10,100)) for q in [.1,.25,.5,.75,.9,.95]}
stat_mean=float(pi@np.array([mu_gate[n] for n in names]))

def build(h):
 n=int(round(1/h)); centers=(np.arange(n)+.5)*h
 layer=np.searchsorted(A[1:-1],centers,side='right'); size=n*M
 L=lil_matrix((size,size))
 for c in range(n-1):
  jl,jr=layer[c],layer[c+1]
  g=D[jl]/h if jl==jr else 1/(h/(2*D[jl])+h/(2*D[jr]))
  for gi,sig in enumerate(states):
   if jl!=jr and sig[jl]==0: continue
   u=c*M+gi;v=(c+1)*M+gi;rate=g/h
   L[u,u]-=rate;L[u,v]+=rate;L[v,u]+=rate;L[v,v]-=rate
 loss=2*D[-1]/h**2
 for gi in range(M):L[(n-1)*M+gi,(n-1)*M+gi]-=loss
 L=L.tocsr();G=lil_matrix((size,size))
 for c in range(n):
  for src in range(M):
   for dst in range(M):G[c*M+dst,c*M+src]+=Q[dst,src]
 G=G.tocsr(); k=int(np.searchsorted(centers,x0)); left,right=k-1,k
 wl=(centers[k]-x0)/h;wr=1-wl
 P=np.zeros((size,M))
 for gi in range(M):P[left*M+gi,gi]=wl;P[right*M+gi,gi]=wr
 return L,G,n,centers,P,left,right,wl,wr

# Exact projection of gate switching onto the fast-equilibrium manifold.
hproj=.03125; Lp,Gp,npj,cp,_,_,_,_,_=build(hproj)
B=np.zeros((npj*M,nr)); C=np.zeros((nr,npj*M))
for j,(i,r0) in enumerate(red):
 sig=states[i]; r=r0+1; q=max([k+1 for k in range(r0) if sig[k]==0],default=0)
 cells=np.where((cp>=A[q])&(cp<A[r]))[0]
 for c in cells:B[c*M+i,j]=1/len(cells);C[j,c*M+i]=1
proj={'mesh_h':hproj,'CB_identity_residual':float(np.linalg.norm(C@B-np.eye(nr),np.inf)),
 'fast_generator_null_residual':float(np.linalg.norm(Lp@B,np.inf)),
 'projected_gate_generator_residual':float(np.linalg.norm(C@Gp@B-R,np.inf))}

# Full finite-volume mean scan.
hmean=.03125; Lm,Gm,nm,cm,Pm,cl,cr,wl,wr=build(hmean)
gammas=[.01,.005,.002,.001,.0005]; mean_scan=[]
for gamma in gammas:
 m=spsolve(-(Lm+gamma*Gm).T.tocsr(),np.ones(nm*M)).reshape(nm,M)
 m0=wl*m[cl]+wr*m[cr]; scaled=gamma*m0
 mean_scan.append({'gamma':gamma,'mean_by_gate':m0.tolist(),'gamma_mean_by_gate':scaled.tolist(),
  'max_closed_state_scaled_error':float(max(abs(scaled[i]-mu_gate[names[i]]) for i in range(M-1))),
  'stationary_weighted_gamma_mean':float(pi@scaled)})

# Full slow-time CDF scan.
hcdf=.125; Lc,Gc,nc,cc,Pc,_,_,_,_=build(hcdf); cdf_scan=[]
for gamma in [.1,.05,.02,.01]:
 K=(Lc/gamma+Gc).tocsr(); rows=[]
 for tau in taus:
  p=expm_multiply(K*tau,Pc); surv=p.reshape(nc,M,M).sum(axis=(0,1)); rows.append((1-surv).tolist())
 diffs=[abs(rows[it][i]-red_cdf[names[i]][it]) for it in range(len(taus)) for i in range(M)]
 cdf_scan.append({'gamma':gamma,'max_error_all_states':float(max(diffs)),
  'max_error_closed_states':float(max(abs(rows[it][i]-red_cdf[names[i]][it]) for it in range(len(taus)) for i in range(M-1))),
  'cdf_by_tau_and_gate':rows})

# Continuum all-open mean limit: frozen mean plus rare first-closure events.
def invD(y): return 1/D[min(int(np.searchsorted(A,y,side='right')-1),N)]
def integ(fun,lo,hi):
 return float(quad(fun,lo,hi,points=[z for z in A[1:-1] if lo<z<hi],epsabs=1e-13,epsrel=1e-13)[0])
m_open=integ(lambda y:y*invD(y),x0,1.)
occ=[integ(lambda y:min(y,a)*invD(y),x0,1.) for a in A[1:-1]]
single=[]
for r in range(N):
 sig=['O']*N;sig[r]='C';single.append(mu_gate[''.join(sig)])
contrib=[al[r]*single[r]*occ[r] for r in range(N)]
mean_ooo_limit=m_open+sum(contrib)
ooo_scan=[{'gamma':x['gamma'],'mean':x['mean_by_gate'][-1],
           'difference_from_limit':x['mean_by_gate'][-1]-mean_ooo_limit} for x in mean_scan]
fit=np.polyfit([x['gamma'] for x in ooo_scan],[x['mean'] for x in ooo_scan],1).tolist()

bench={'N':N,'bounds':A.tolist(),'D':D.tolist(),'alpha':al.tolist(),'beta':be.tolist(),'x0':x0,
 'states':names,'mean_mesh_h':hmean,'cdf_mesh_h':hcdf,'projection_mesh_h':hproj,
 'mean_gammas':gammas,'cdf_gammas':[.1,.05,.02,.01],'slow_times':taus}
input_sha=hashlib.sha256(json.dumps(bench,sort_keys=True,separators=(',',':')).encode()).hexdigest()
source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
cpu='unknown'
try:cpu=next(x.split(':',1)[1].strip() for x in Path('/proc/cpuinfo').read_text().splitlines() if x.lower().startswith('model name'))
except Exception:pass
out={'benchmark':bench,
 'reduced_ctmc':{'states':[{'gate':names[i],'rightmost_closed_interface':r+1} for i,r in red],
  'generator':R.tolist(),'absorption_rates':absorb.tolist(),'column_balance_residual':bal,'spectral_gap':gap,
  'mean_slow_time_by_gate':mu_gate,'cdf_by_gate':red_cdf,'stationary_weights':pi.tolist(),
  'stationary_atom_at_zero':atom,'stationary_mean_slow_time_coefficient':stat_mean,
  'stationary_slow_cdf':stat_cdf,'stationary_slow_quantiles':stat_q},
 'projection_validation':proj,'full_fv_mean_scan':mean_scan,'full_fv_slow_cdf_scan':cdf_scan,
 'all_open_mean_limit':{'frozen_all_open_mean':m_open,'occupation_time_below_interfaces':occ,
  'single_closed_gate_slow_means':single,'rare_closure_contributions':contrib,
  'predicted_physical_mean_limit':mean_ooo_limit,'finite_gamma_scan':ooo_scan,
  'linear_extrapolation_intercept_slope':fit},
 'provenance':{'source_sha256':source_sha,'input_sha256':input_sha,'date':'2026-12-07',
  'platform':platform.platform(),'architecture':platform.machine(),'cpu':cpu,'visible_cpu_count':os.cpu_count(),
  'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__},
 'runtime_seconds':time.perf_counter()-T0,
 'status':'N3_SLOW_GATING_REDUCED_CTMC_AND_FULL_FV_VALIDATION'}
Path('/mnt/data/n3_slow_gating_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'reduced_states':nr,'projection':proj,'mean_coefficients':mu_gate,
 'stationary_mean_coefficient':stat_mean,'stationary_atom':atom,
 'mean_scan':[{k:v for k,v in x.items() if k not in ('mean_by_gate','gamma_mean_by_gate')} for x in mean_scan],
 'cdf_scan':[{k:v for k,v in x.items() if k!='cdf_by_tau_and_gate'} for x in cdf_scan],
 'all_open_mean_limit':out['all_open_mean_limit'],'runtime':out['runtime_seconds']},indent=2))
