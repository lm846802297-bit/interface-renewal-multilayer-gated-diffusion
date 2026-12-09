import csv, json, hashlib, numpy as np, scipy, platform, sys, os
from pathlib import Path
import sys as _sys
_sys.path.insert(0,'/mnt/data')
import n3_first_passage as m
raw=Path('/mnt/data/n3_fpt_mc_raw.csv')
cpp_source=Path('/mnt/data/n3_fpt_mc.cpp')
manifest={'N':3,'h':0.0625,'ntraj_per_initial_gate':10000,'seed':20261208,'x0':m.X0,'bounds':m.BOUNDS.tolist(),'D':m.D.tolist(),'alpha':m.ALPHA.tolist(),'beta':m.BETA.tolist(),'right_boundary':'absorbing','left_boundary':'reflecting'}
input_sha=hashlib.sha256(json.dumps(manifest,sort_keys=True,separators=(',',':')).encode()).hexdigest()
data={g:[] for g in range(m.M)}
with raw.open() as f:
    for row in csv.DictReader(f): data[int(row['initial_gate'])].append(float(row['hit_time']))
times=[0.5,1.0,2.0,4.0,8.0,12.0]
h=0.0625
fv_rows,fv_diag=m.fv_fpt(h,times)
L,n,loss=m.fv_generator(h)
p0=m.initial_mass(h,n)
from scipy.sparse.linalg import spsolve
mean_prob=spsolve(-L,p0)
mean_fv=np.ones(n*m.M)@mean_prob
states=[''.join('O' if b else 'C' for b in st) for st in m.STATES]
rows=[]
for g in range(m.M):
    a=np.asarray(data[g]); ntraj=len(a)
    cdf=[]; se=[]; fv_cdf=[]
    for i,t in enumerate(times):
        p=float(np.mean(a<=t)); cdf.append(p); se.append(float(np.sqrt(p*(1-p)/ntraj))); fv_cdf.append(float(fv_rows[i]['cdf'][g]))
    rows.append({'initial_gate':states[g],'ntraj':ntraj,'mean_hit_time_mc':float(a.mean()),'mean_hit_time_mc_se':float(a.std(ddof=1)/np.sqrt(ntraj)),'mean_hit_time_fv':float(mean_fv[g]),'cdf_times':times,'cdf_mc':cdf,'cdf_mc_se':se,'cdf_fv':fv_cdf,'cdf_max_abs_error_vs_fv':float(np.max(np.abs(np.array(cdf)-np.array(fv_cdf))))})
# Compare MC CDF and deterministic FV using binomial z scores.
z=[]
for g,row in enumerate(rows):
 for i,t in enumerate(times):
  p=row['cdf_mc'][i]; q=row['cdf_fv'][i]; se=row['cdf_mc_se'][i]
  if se>0: z.append(abs(p-q)/se)
piC=m.ALPHA/(m.ALPHA+m.BETA); piO=m.BETA/(m.ALPHA+m.BETA)
pi=[]
for st in m.STATES:
 p=1.0
 for r,b in enumerate(st): p*=piO[r] if b else piC[r]
 pi.append(p)
pi=np.array(pi)
summary={
 'benchmark':{'N':3,'h':h,'ntraj_per_initial_gate':len(data[0]),'seed':20261208,'x0':m.X0,'times':times,'bounds':m.BOUNDS.tolist(),'D':m.D.tolist(),'alpha':m.ALPHA.tolist(),'beta':m.BETA.tolist(),'states':states},
 'provenance':{'raw_csv_sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),'cpp_source_sha256':hashlib.sha256(cpp_source.read_bytes()).hexdigest(),'analysis_source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_manifest_sha256':input_sha,'platform':platform.platform(),'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'compiler':'g++ 14.2.0 -O3 -std=c++17 -march=native'},
 'finite_volume':{'weighted_symmetry_relative_residual':fv_diag['weighted_symmetry_relative_residual'],'absorbing_boundary_loss_rate':512.0,'generator_column_sum_identity_residual':float(abs(fv_diag['generator_mass_residual']-512.0)),'min_eigenvalue':fv_diag['minimum_eigenvalue'],'max_eigenvalue':fv_diag['maximum_eigenvalue']},
 'monte_carlo':{'mean_absolute_cdf_z_score':float(np.mean(z)),'median_absolute_cdf_z_score':float(np.median(z)),'fraction_cdf_points_within_2se':float(np.mean(np.array(z)<=2.0)),'max_cdf_abs_error_vs_fv':max(r['cdf_max_abs_error_vs_fv'] for r in rows),'stationary_initial_gate_weights':pi.tolist(),'stationary_mixture_mean_mc':float(pi@np.array([r['mean_hit_time_mc'] for r in rows])),'stationary_mixture_mean_fv':float(pi@mean_fv),'per_initial_state':rows},
 'status':'INDEPENDENT_GILLESPIE_FIRST_PASSAGE_CDF_AND_MEAN_VS_EXACT_FINITE_VOLUME_CTMC'
}
Path('/mnt/data/n3_fpt_mc_comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps({'mc':summary['monte_carlo'],'fv':summary['finite_volume']},indent=2))
