#!/usr/bin/env python3
"""Plot compact, provenance-tracked N=2/N=3 transient layer occupation data."""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
DATA=json.loads((ROOT/'figure-data/layer-time-domain-curve-data.json').read_text())
TIMES=np.asarray(DATA['times'],dtype=float)
OUT=ROOT/'figures'
OUT.mkdir(parents=True,exist_ok=True)

# Figure 8: stationary-age transient occupation, Renewal vs direct FV.
fig,axes=plt.subplots(1,2,figsize=(11,4.4),constrained_layout=True)
for ax,model in zip(axes,DATA['models']):
    n=model['N']
    renewal=np.asarray(model['stationary_initial_P'],dtype=float)
    fv=np.asarray(model['direct_fv_8_cells_stationary_P'],dtype=float)
    for j in range(n+1):
        ax.plot(TIMES,renewal[j],marker='o',label=f'Renewal L{j+1}')
        ax.plot(TIMES,fv[:,j],linestyle='--',alpha=.75,label=f'FV L{j+1}')
    ax.set_title(f'N={n}')
    ax.set_xlabel('Time t')
    ax.set_ylabel(r'$P_j(t)$')
    ax.set_ylim(bottom=0)
    ax.grid(alpha=.25)
    ax.legend(fontsize=7,ncol=2)
fig.suptitle('Transient layer occupation: Talbot Renewal vs direct FV')
fig.savefig(OUT/'transient_layer_occupation.png',dpi=240,bbox_inches='tight')
fig.savefig(OUT/'transient_layer_occupation.pdf',bbox_inches='tight')
plt.close(fig)

# Figure 9: N=3 dependence on the eight deterministic initial gate states.
model=DATA['models'][1]
configs=model['deterministic_gate_order']
values05=np.asarray(model['deterministic_initial_P_at_t0.5'],dtype=float)
values4=np.asarray(model['deterministic_initial_P_at_t4'],dtype=float)
fig,axes=plt.subplots(1,2,figsize=(11,4.4),constrained_layout=True)
width=.09; x=np.arange(4)
for ax,values,t in zip(axes,[values05,values4],[.5,4.0]):
    for k,config in enumerate(configs):
        ax.bar(x+(k-3.5)*width,values[k],width,label=config)
    ax.set_xticks(x,[f'Layer {j+1}' for j in range(4)])
    ax.set_title(f'N=3, t={t:g}')
    ax.set_ylabel(r'$P_j(t)$')
    ax.set_ylim(0, float(values.max())*1.55)
    ax.grid(axis='y',alpha=.25)
    ax.legend(fontsize=7,ncol=4,loc='upper center')
fig.suptitle('N=3 layer occupation by initial gate configuration')
fig.savefig(OUT/'n3_initial_gate_configuration.png',dpi=240,bbox_inches='tight')
fig.savefig(OUT/'n3_initial_gate_configuration.pdf',bbox_inches='tight')
plt.close(fig)
