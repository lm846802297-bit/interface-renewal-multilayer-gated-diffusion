import json, hashlib, platform, sys, time
from pathlib import Path
import numpy as np
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import spsolve

A=np.array([0.,.25,.5,.75,1.]);D=np.array([.7,1.2,.5,1.]);al=np.array([1.3,.6,.9]);be=np.array([.8,1.1,.4]);N=3;M=8;x0=.1325
states=[tuple((i>>(N-1-r))&1 for r in range(N)) for i in range(M)]
Q=np.zeros((M,M));I2=np.eye(2)
for r in range(N):
 q=np.array([[-be[r],al[r]],[be[r],-al[r]]]);z=np.array([[1.]])
 for k in range(N):z=np.kron(z,q if k==r else I2)
 Q+=z
pi=np.array([np.prod([be[r]/(al[r]+be[r]) if b else al[r]/(al[r]+be[r]) for r,b in enumerate(st)]) for st in states])
rho=(al/be)/np.sqrt(al+be)*(1/np.sqrt(D[:-1])+1/np.sqrt(D[1:]))

def transfer_mats(s):
 out=[]
 for j in range(N+1):
  L=A[j+1]-A[j];k=np.sqrt(s/D[j]);c=np.cosh(k*L);sh=np.sinh(k*L)
  out.append(np.array([[c,sh/(D[j]*k)],[D[j]*k*sh,c]]))
 return out

def fpt_transfer(s,resist):
 mats=transfer_mats(s);T=np.eye(2)
 for j in range(N+1):
  T=mats[j]@T
  if j<N:T=np.array([[1.,resist[j]],[0.,1.]])@T
 return np.cosh(np.sqrt(s/D[0])*x0)/T[0,0]

def first_correction(s):
 mats=transfer_mats(s)
 T0=np.eye(2)
 for m in mats:T0=m@T0
 f0=np.cosh(np.sqrt(s/D[0])*x0)/T0[0,0]
 coeff=0.
 for r in range(N):
  left=np.eye(2)
  for j in range(r+1):left=mats[j]@left
  right=np.eye(2)
  for j in range(r+1,N+1):right=mats[j]@right
  E=np.array([[0.,1.],[0.,0.]])
  dT=right@E@left
  coeff += rho[r]*(-f0*dT[0,0]/T0[0,0])
 return f0,coeff

def build(h,gamma):
 n=int(round(1/h)); centers=(np.arange(n)+.5)*h; layer=np.searchsorted(A[1:-1],centers,side='right'); size=n*M
 L=lil_matrix((size,size),dtype=float)
 for c in range(n-1):
  jl,jr=layer[c],layer[c+1]
  g=D[jl]/h if jl==jr else 1/(h/(2*D[jl])+h/(2*D[jr]))
  for gi,st in enumerate(states):
   if jl!=jr and st[jl]==0:continue
   u=c*M+gi;v=(c+1)*M+gi;rate=g/h
   L[u,u]-=rate;L[v,u]+=rate;L[v,v]-=rate;L[u,v]+=rate
 loss=2*D[-1]/h**2
 for gi in range(M):L[(n-1)*M+gi,(n-1)*M+gi]-=loss
 for c in range(n):
  for src in range(M):
   for dst in range(M):L[c*M+dst,c*M+src]+=gamma*Q[dst,src]
 return L.tocsc(),n,centers,loss

def init(h,n,centers):
 P=np.zeros((n*M,M));k=int(np.searchsorted(centers,x0))
 if k==0:P[:M,:]=np.eye(M)
 elif k==n:P[(n-1)*M:n*M,:]=np.eye(M)
 else:
  wl=(centers[k]-x0)/h;wr=1-wl
  P[(k-1)*M:k*M,:]=wl*np.eye(M);P[k*M:(k+1)*M,:]=wr*np.eye(M)
 return P

def fv_fpt(h,gamma,s):
 L,n,c,loss=build(h,gamma);P=init(h,n,c)
 X=spsolve(s*eye(n*M,format='csc')-L,P)
 flux=np.zeros(n*M);flux[(n-1)*M:n*M]=loss
 return flux@X

def fv_mean(h,gamma):
 L,n,c,loss=build(h,gamma)
 m=spsolve(-L.T.tocsc(),np.ones(n*M)).reshape(n,M)
 k=int(np.searchsorted(c,x0));wl=(c[k]-x0)/h;wr=1-wl
 return wl*m[k-1]+wr*m[k]

start=time.perf_counter();ss=[.2,.7,2.0]
fast_limit={};
for s in ss:
 f0,C=first_correction(s)
 eps_fd=1e-6
 c_fd=(fpt_transfer(s,eps_fd*rho)-fpt_transfer(s,np.zeros(N)))/eps_fd
 fast_limit[str(s)]={'fully_open_transform':float(f0),'sqrt_gamma_coefficient':float(C),
  'finite_difference_coefficient':float(c_fd),'coefficient_check_abs_error':float(abs(c_fd-C)),
  'rho':rho.tolist(),'first_order_approx':{str(g):float(f0+C/np.sqrt(g)) for g in [64,256,1024,4096,16384]}}

transform_rows=[]
for gamma in [64.,256.,1024.,4096.,16384.]:
 for h in ([.005,.0025,.00125] if gamma<=256 else ([.0025,.00125,.000625] if gamma<=4096 else [.00125,.000625,.0003125])):
  for s in ss:
   fv=fv_fpt(h,gamma,s);f0,C=first_correction(s)
   pred=fpt_transfer(s,rho/np.sqrt(gamma))
   transform_rows.append({'gamma':gamma,'h':h,'s':s,'fv_by_initial_gate':fv.tolist(),
    'stationary_average_fv':float(pi@fv),'max_gate_spread':float(fv.max()-fv.min()),
    'fully_open_transform':float(f0),'first_correction_coefficient':float(C),
    'first_order_transform':float(f0+C/np.sqrt(gamma)),
    'contact_resistance_transform':float(pred),
    'weighted_relerr_vs_contact_resistance':float(abs(pi@fv-pred)/abs(pred)),
    'scaled_correction_numeric':float(np.sqrt(gamma)*(pi@fv-f0)),
    'scaled_correction_analytic':float(C),
    'first_order_transform':float(f0+C/np.sqrt(gamma)),
    'first_order_relerr':float(abs(pi@fv-(f0+C/np.sqrt(gamma)))/abs(f0+C/np.sqrt(gamma)))})

m0=sum(np.trapz(np.array([0.]),np.array([0.])) for _ in [])
m0=sum((A[j+1]**2-max(A[j],x0)**2)/(2*D[j]) for j in range(N+1) if A[j+1]>x0)
m1=float(np.dot(A[1:-1],rho))
mean_coefficient_check=[]
for s0 in [1e-4,1e-3,1e-2]:
 _,Cs=first_correction(s0)
 mean_coefficient_check.append({'s':s0,'minus_C_over_s':float(-Cs/s0),'analytic_mean_coefficient':m1})
mean_rows=[]
for gamma in [64.,256.,1024.,4096.,16384.]:
 for h in ([.005,.0025,.00125] if gamma<=256 else ([.0025,.00125,.000625] if gamma<=4096 else [.00125,.000625,.0003125])):
  m=fv_mean(h,gamma)
  mean_rows.append({'gamma':gamma,'h':h,'mean_by_initial_gate':m.tolist(),
   'stationary_mean':float(pi@m),'open_mean':float(m0),'first_mean_coefficient':m1,
   'first_order_mean':float(m0+m1/np.sqrt(gamma)),
   'scaled_mean_correction':float(np.sqrt(gamma)*(pi@m-m0)),
   'scaled_mean_coefficient':m1,'max_gate_spread':float(m.max()-m.min())})

mean_richardson=[]
for gamma in [1024.,4096.,16384.]:
 rows=[r for r in mean_rows if r['gamma']==gamma]
 rows=sorted(rows,key=lambda r:r['h'])
 fine,coarse=rows[0],rows[1]
 extrap=fine['stationary_mean']+(fine['stationary_mean']-coarse['stationary_mean'])/3.0
 pred=m0+m1/np.sqrt(gamma)
 mean_richardson.append({'gamma':gamma,'fine_h':fine['h'],'coarse_h':coarse['h'],'richardson_stationary_mean':float(extrap),'first_order_prediction':float(pred),'absolute_difference':float(abs(extrap-pred))})

bench={'bounds':A.tolist(),'D':D.tolist(),'alpha_bar':al.tolist(),'beta_bar':be.tolist(),'x0':x0,
 'gamma_values':[64,256,1024,4096,16384],'transform_s':[.2,.7,2.0],
 'transform_gamma':[64,256,1024,4096,16384],'mean_meshes':{'64':[.005,.0025,.00125],'256':[.005,.0025,.00125],'1024':[.0025,.00125,.000625],'4096':[.0025,.00125,.000625],'16384':[.00125,.000625,.0003125]}}
out={'benchmark':bench,'fast_limit':fast_limit,'transform_validation':transform_rows,
 'mean_validation':mean_rows,'mean_richardson_extrapolation':mean_richardson,'mean_asymptotic_coefficients':{'fully_open_mean':float(m0),'sqrt_gamma_correction':m1,'rho_by_interface':rho.tolist(),'small_s_transform_check':mean_coefficient_check},
 'provenance':{'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
  'input_sha256':hashlib.sha256(json.dumps(bench,sort_keys=True).encode()).hexdigest(),
  'date':'2026-12-07','platform':platform.platform(),'python':sys.version,'numpy':np.__version__,'scipy':__import__('scipy').__version__,
  'cpu':next((x.split(':',1)[1].strip() for x in Path('/proc/cpuinfo').read_text().splitlines() if x.lower().startswith('model name')),'unknown')},
 'runtime_seconds':time.perf_counter()-start}
Path('/mnt/data/fast_gate_asymptotic_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'runtime':out['runtime_seconds'],'mean_coeff':out['mean_asymptotic_coefficients'],
 'transform':[{'g':r['gamma'],'h':r['h'],'relerr':r['weighted_relerr_vs_contact_resistance'],'scaled':r['scaled_correction_numeric'],'C':r['scaled_correction_analytic']} for r in transform_rows],
 'means':[{'g':r['gamma'],'h':r['h'],'mean':r['stationary_mean'],'scaled':r['scaled_mean_correction'],'m1':m1,'spread':r['max_gate_spread']} for r in mean_rows]},indent=2))
