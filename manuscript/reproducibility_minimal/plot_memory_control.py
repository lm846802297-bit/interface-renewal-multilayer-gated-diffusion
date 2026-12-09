from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
results=root/'results'
figures=root/'figures'
figures.mkdir(exist_ok=True)
weibull=json.loads((results/'memory_control_weibull_age4_fv8_full.json').read_text())
exponential=json.loads((results/'memory_control_exp_age4_fv8_full.json').read_text())
times=np.asarray(weibull['times'],float)
p4_w=np.asarray(weibull['P'],float)[:,3]
p4_e=np.asarray(exponential['P'],float)[:,3]
difference=p4_w-p4_e
vectors_w=np.asarray(weibull['P'],float)
vectors_e=np.asarray(exponential['P'],float)
full_relative=np.linalg.norm(vectors_w-vectors_e,axis=1)/np.linalg.norm(vectors_w,axis=1)

fig,axes=plt.subplots(2,1,figsize=(7.2,6.2),sharex=True,
                      gridspec_kw={'height_ratios':[2.2,1.0]})
axes[0].plot(times,p4_w,'o-',label='Weibull gates')
axes[0].plot(times,p4_e,'s--',label='Mean-matched exponential gates')
axes[0].set_ylabel(r'Deepest-layer occupation $P_4(t)$')
axes[0].legend(frameon=False)
axes[0].grid(True,alpha=0.25)
axes[0].set_title('Effect of non-exponential gate memory at matched mean dwell times')
axes[1].plot(times,difference,'o-')
axes[1].axhline(0,linewidth=0.8)
axes[1].set_xlabel(r'Time $t$')
axes[1].set_ylabel('Absolute difference')
axes[1].grid(True,alpha=0.25)
fig.text(0.5,0.01,'N=3; D=(0.7, 1.2, 0.5, 1.0); four age bins/state; eight FV cells/layer; initial gates CCC at age zero.',
         ha='center',fontsize=8)
fig.tight_layout(rect=[0,0.045,1,1])
fig.savefig(figures/'figure11_weibull_vs_exponential_memory.pdf',bbox_inches='tight')
fig.savefig(figures/'figure11_weibull_vs_exponential_memory.png',dpi=220,bbox_inches='tight')
plt.close(fig)

comparison={
 'times':times.tolist(),
 'P4_weibull':p4_w.tolist(),
 'P4_exponential':p4_e.tolist(),
 'absolute_difference':difference.tolist(),
 'relative_difference_vs_weibull':(difference/np.maximum(p4_w,1e-14)).tolist(),
 'full_vector_relative_difference':full_relative.tolist()
}
(results/'memory_control_comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
with (results/'memory_control_comparison.csv').open('w') as handle:
 handle.write('time,P4_weibull,P4_exponential,absolute_difference,relative_difference_vs_weibull,full_vector_relative_difference\n')
 for i,t in enumerate(times):
  handle.write(f'{t:.8g},{p4_w[i]:.12g},{p4_e[i]:.12g},{difference[i]:.12g},'
               f'{comparison["relative_difference_vs_weibull"][i]:.12g},'
               f'{full_relative[i]:.12g}\n')
print(json.dumps(comparison,indent=2))
