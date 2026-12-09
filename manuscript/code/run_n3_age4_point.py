#!/usr/bin/env python3
import sys,time,json,hashlib
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import layer_time_domain as m

N,NA=3,4
t=float(sys.argv[1]); degree=int(sys.argv[2]) if len(sys.argv)>2 else 16
ctx=m.build_context(N,NA)
st=time.time(); vals=m.invert_renewal(ctx,t,degree); elapsed=time.time()-st
out={'N':N,'age_bins_per_gate_state':NA,'time':t,'talbot_degree':degree,'epsilon_over_layer_width':0.01,'labels':ctx['labels'],'P':vals.tolist(),'minimum':float(vals.min()),'mass_error':float(max(abs(vals.sum(axis=0)-1.0))),'runtime_s':elapsed,'source_sha256':hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest()}
OUT=HERE/'outputs'
OUT.mkdir(parents=True,exist_ok=True)
p=OUT/f'N3_age4_t{t:g}_d{degree}.json'
p.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'file':str(p),'time':t,'degree':degree,'runtime_s':elapsed,'minimum':out['minimum'],'mass_error':out['mass_error']}),flush=True)
