import sys,json,time
from pathlib import Path
import numpy as np
import layer_time_domain as model

N=int(sys.argv[1]); na=int(sys.argv[2]); cells=int(sys.argv[3])
ctx=model.build_context(N,na)
ctx['rhos']=ctx['rhos'][:,:1]; ctx['labels']=ctx['labels'][:1]
times=np.array([0.0]+model.TIMES.tolist())
started=time.time(); values,meta=model.fv_time_curves(ctx,cells,times)
out={'N':N,'age_bins_per_gate_state':na,'cells_per_layer':cells,'times':times.tolist(),
     'P':values[:,:,0].tolist(),'minimum':float(values.min()),
     'mass_error':float(np.max(np.abs(values.sum(axis=1)-1.0))),
     'metadata':meta,'runtime_seconds':time.time()-started}
path=Path(f'FV_N{N}_a{na}_cells{cells}.json')
path.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'file':str(path),'minimum':out['minimum'],'mass_error':out['mass_error'],'runtime_seconds':out['runtime_seconds']}))
