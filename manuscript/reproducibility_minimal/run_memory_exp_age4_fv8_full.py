import sys,json,time
from pathlib import Path
import numpy as np
from scipy.special import gamma
sys.path.insert(0,str(Path(__file__).resolve().parent))
import layer_time_domain as m
base=dict(m.MODELS[3])
mu_c=base['tauC']*gamma(1+1/base['kC'])
mu_o=base['tauO']*gamma(1+1/base['kO'])
cutoff=base['cutoff_multiple']*max(base['tauC'],base['tauO'])
exp=dict(base)
exp.update(kC=1.,kO=1.,tauC=float(mu_c),tauO=float(mu_o),
           cutoff_multiple=float(cutoff/max(mu_c,mu_o)))
m.MODELS[3]=exp
ctx=m.build_context(3,4)
ctx['rhos']=ctx['rhos'][:,1:2]
ctx['labels']=['CCC_age_bin_0']
times=np.array([0.1,0.25,0.5,1.,2.,4.,8.])
started=time.time()
values,meta=m.fv_time_curves(ctx,8,times)
values=values[:,:,0]
record={'model':'Exponential_mean_matched','times':times.tolist(),'P':values.tolist(),
        'mass_error':float(np.max(np.abs(values.sum(axis=1)-1))),
        'minimum':float(values.min()),'runtime_s':time.time()-started,
        'metadata':meta}
out=Path(__file__).resolve().parent/'results'/'memory_control_exp_age4_fv8_full.json'
out.parent.mkdir(parents=True,exist_ok=True)
out.write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps({'runtime_s':record['runtime_s'],'mass_error':record['mass_error'],
                  'minimum':record['minimum'],'P4':values[:,3].tolist()},indent=2))
