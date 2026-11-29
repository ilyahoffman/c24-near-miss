from pathlib import Path
import csv,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
P=Path(__file__).parent
rows=list(csv.DictReader(open(P/'S129_50_root_near_miss_survey.csv')))
x=np.array([float(r['closing_error']) for r in rows])
y=np.array([float(r['min_separation']) for r in rows])
idx=np.array([int(r['root_index']) for r in rows]); m=(x>0)
fig,ax=plt.subplots(figsize=(7.2,3.5),dpi=190)
fig.patch.set_facecolor('white');ax.set_facecolor('#fdfdfc')
ax.scatter(x[m],y[m],c='#8b99a8',alpha=.28,s=10,linewidths=0,rasterized=False,label='All 1,832 numerical completions')
mask=(idx==45)
ax.scatter(x[mask],y[mask],facecolors='none',edgecolors='#28648e',s=26,linewidths=.8,alpha=.65,label='Root 45')
first=np.argmin(x);other=np.where(idx!=45)[0][np.argmin(x[idx!=45])]
ax.scatter([x[first]],[y[first]],s=80,color='#ba4939',edgecolors='white',linewidths=.6,zorder=5)
ax.annotate('selected near miss\nroot 45', xy=(x[first],y[first]),xytext=(.00035,.11),fontsize=9,color='#8a2f27',arrowprops=dict(arrowstyle='-',color='#ba4939',lw=.9))
ax.scatter([x[other]],[y[other]],s=55,color='#2c6f95',edgecolors='white',linewidths=.5,zorder=5)
ax.annotate('best other listed core\nroot 37',xy=(x[other],y[other]),xytext=(.004,.18),fontsize=9,color='#245471',arrowprops=dict(arrowstyle='-',color='#2c6f95',lw=.9))
ax.set_xscale('log');ax.set_xlim(7e-5,4.3);ax.set_ylim(-.005,.40)
ax.set_ylabel('Minimum distance between distinct points',fontsize=10)
ax.set_xlabel(r'Closing residual $\epsilon=\left||p_{17}-p_{19}|-1\right|$  (log scale)',fontsize=10)
ax.grid(True,which='major',alpha=.12,color='#455c70')
for spine in ['top','right']:ax.spines[spine].set_visible(False)
for spine in ['left','bottom']:ax.spines[spine].set_color('#a3adb4')
ax.tick_params(labelsize=9,colors='#394b57')
ax.legend(loc='upper right',fontsize=8,frameon=False)
fig.subplots_adjust(left=.12,right=.98,bottom=.19,top=.96)
fig.savefig(P/'C24_S129_survey.pdf')
fig.savefig(P/'C24_S129_survey.png',dpi=200)
plt.close(fig)
