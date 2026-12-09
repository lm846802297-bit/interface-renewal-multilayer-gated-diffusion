#!/usr/bin/env python3
import sys,time,json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import layer_time_domain as m

ctx=m.build_context(3,4)
ctx['rhos']=ctx['rhos'][:,:1]
ctx['labels']=ctx['labels'][:1]
times=np.array([0.1,0.5,1.0,4.0,12.0])
st=time.time()
val,meta=m.fv_time_curves(ctx,4,times)
out={'N':3,'age_bins_per_state':4,'cells_per_layer':4,'times':times.tolist(),'values':val[:,:,0].tolist(),'metadata':meta,'runtime_s':time.time()-st,'mass_error':float(np.max(np.abs(val[:,:,0].sum(axis=1)-1))),'minimum':float(val.min())}
OUT=HERE/'outputs'
OUT.mkdir(parents=True,exist_ok=True)
p=OUT/'N3_age4_FV4.json'
p.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'file':str(p),'runtime_s':out['runtime_s'],'mass_error':out['mass_error'],'minimum':out['minimum']}),flush=True)
