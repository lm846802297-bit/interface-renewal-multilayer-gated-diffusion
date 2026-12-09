#!/usr/bin/env python3
"""Independent checks of Weibull stationary hazard moments and survival weights."""
import hashlib, json, math, os, platform, sys, time
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import gamma

ROOT = Path(__file__).resolve().parents[1]
IP = ROOT / 'data/weibull_stationary_trace_inputs.json'
OP = ROOT / 'data/weibull_stationary_trace_validation.json'
I = json.loads(IP.read_text())
G = [{s: (v[s]['k'], v[s]['tau']) for s in ('C', 'O')} for v in I['gates']]

def psi(a, k, tau): return math.exp(-((a / tau) ** k))
def haz(a, k, tau): return k * a ** (k - 1) / tau ** k
def mu(k, tau): return tau * float(gamma(1 + 1 / k))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

t0 = time.perf_counter(); rng = np.random.default_rng(I['seed'])
moment_cases=0; max_abs=0.; max_rel=0.
for r, gate in enumerate(G):
    T=sum(mu(*v) for v in gate.values())
    for state, (k,tau) in gate.items():
        q, qe=quad(lambda a: haz(a,k,tau)**2*psi(a,k,tau)/T, 0, np.inf,
                   epsabs=I['quadrature_epsabs'], epsrel=I['quadrature_epsrel'], limit=500)
        exact=k*float(gamma(2-1/k))/(T*tau); ae=abs(q-exact); re=ae/max(abs(exact),1e-300)
        max_abs=max(max_abs,ae); max_rel=max(max_rel,re)
        moment_cases += 1
max_res=0.; max_S=0.
for _ in range(I['random_identity_points']):
    states=['C' if rng.integers(0,2)==0 else 'O' for _ in G]
    r=int(rng.integers(0,len(G))); b=rng.uniform(0,5,len(G)-1); t=float(rng.uniform(0,2))
    Tr=sum(mu(*G[r][s]) for s in ('C','O')); S=1.; q=0
    for j,s in enumerate(states):
        k,tau=G[j][s]
        if j==r: S*=psi(t,k,tau)
        else:
            bj=float(b[q]); q+=1; S*=psi(bj+t,k,tau)/psi(bj,k,tau)
    left=S*S; q=0
    for j,s in enumerate(states):
        if j==r: continue
        k,tau=G[j][s]; bj=float(b[q]); q+=1
        Tj=sum(mu(*G[j][z]) for z in ('C','O'))
        left*=psi(bj,k,tau)/Tj
    right=Tr*S; q=0
    for j,s in enumerate(states):
        k,tau=G[j][s]; aj=t if j==r else float(b[q])+t
        if j!=r: q+=1
        Tj=sum(mu(*G[j][z]) for z in ('C','O'))
        right*=psi(aj,k,tau)/Tj
    max_res=max(max_res,abs(left-right)/max(abs(right),1e-300)); max_S=max(max_S,S)
result=dict(task='Weibull stationary-age trace identity validation',parameters=G,
 seed=I['seed'],random_identity_points=I['random_identity_points'],hazard_moment_cases=moment_cases,
 max_abs_moment_error=max_abs,max_rel_moment_error=max_rel,
 max_survival_factor=max_S,max_survival_identity_residual=max_res,
 runtime_seconds=time.perf_counter()-t0,
 environment=dict(platform=platform.platform(),python=sys.version,numpy=np.__version__,
 scipy=scipy.__version__,machine=platform.machine(),processor='Intel Xeon Platinum 8573C',cpu_count=os.cpu_count()),
 source_sha256=sha(Path(__file__)),input_sha256=sha(IP))
OP.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
print(json.dumps({k:result[k] for k in ('source_sha256','input_sha256','max_abs_moment_error','max_rel_moment_error','max_survival_factor','max_survival_identity_residual','runtime_seconds')},indent=2))
