#!/usr/bin/env python3
"""Reproduce the fMOST target-composition panels (Figure 1B-D) from the corrected target-prior tables.

Panel B: target-projecting fMOST neurons (%) by source projection class (CPN_like / SCPN / CThPN).
Panels C-D: target x source-group dot matrices for CPN_like (IT) and SCPN (PT), with fMOST neuron counts.

Note: the final journal Figure 1B-D was assembled/annotated in Illustrator; this script generates the
data-driven vector panels from the same source tables, with the six grouped source groups available locally.
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DATA = os.path.join(ROOT, 'data', 'fmost')
OUT = os.path.abspath(os.path.join(HERE, '..', 'figures_reproduced')); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.titlesize':9,'axes.labelsize':7.5,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
TARGET_ORDER=['VTA-I','LHA-I','CP','ACB-I','RSP-I','BLA-I','AId','ECT-I']
TARGET_LABEL={'VTA-I':'VTA-I','LHA-I':'LHA-I','CP':'CP-I/CP-C','ACB-I':'ACB-I','RSP-I':'RSP-I','BLA-I':'BLA-I','AId':'AId-I/AId-C','ECT-I':'ECT-I'}
SOURCE_ORDER=['Frontal_ORB_Insula','SSp_SSs','VIS','AUD','MOp','Assoc_Limbic']
SOURCE_LABEL={'Frontal_ORB_Insula':'PFC/ORB','SSp_SSs':'SSp/SSs','VIS':'VIS','AUD':'AUD','MOp':'MOp','Assoc_Limbic':'Assoc_Limbic'}
CLS_ORDER=['CPN_like','SCPN','CThPN']; CLS_LABEL={'CPN_like':'CPN (IT)','SCPN':'SCPN (PT)','CThPN':'CThPN (CT)'}; CLS_COL={'CPN_like':'#2E6DA4','SCPN':'#D94801','CThPN':'#8C6BB1'}
long=pd.read_csv(os.path.join(DATA,'source_group_class_target_prior_long.csv'))
piv=long.pivot_table(index='target_area',columns='class_coarse',values='fMOST_n',aggfunc='sum').fillna(0).reindex(TARGET_ORDER)
# ---------- B stacked bars ----------
fig,ax=plt.subplots(figsize=(7.2,4.3)); left=np.zeros(len(TARGET_ORDER)); tot_all=piv[CLS_ORDER].sum(axis=1).to_numpy(float)
for c in CLS_ORDER:
    vals=piv[c].to_numpy(float); pct=100*vals/tot_all
    ax.barh(range(len(TARGET_ORDER)),pct,left=left,color=CLS_COL[c],height=.72,label=CLS_LABEL[c],edgecolor='white',lw=.4)
    for i,(v,l) in enumerate(zip(pct,left)):
        if v>=7: ax.text(l+v/2,i,f'{v:.0f}%',ha='center',va='center',fontsize=6.2,color='white')
    left+=pct
ax.set_yticks(range(len(TARGET_ORDER))); ax.set_yticklabels([TARGET_LABEL[t] for t in TARGET_ORDER]); ax.invert_yaxis(); ax.set_xlim(0,100); ax.set_xlabel('Target-projecting fMOST neurons (%)'); ax.set_ylabel('Axon target region'); ax.legend(frameon=False,fontsize=6.5,loc='lower center',bbox_to_anchor=(.5,1.02),ncol=3); ax.set_title('B  Target-projecting fMOST neurons by source class',loc='left',fontweight='bold',fontsize=9.5,pad=22); ax.spines[['top','right']].set_visible(False); ax.tick_params(length=2)
fig.tight_layout(); fig.savefig(os.path.join(OUT,'Figure1B_fmost_target_class_composition.png'),dpi=600,bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Figure1B_fmost_target_class_composition.pdf'),bbox_inches='tight'); plt.close(fig)
# ---------- C/D dot matrices ----------
fig,axes=plt.subplots(1,2,figsize=(9.5,4.2),sharey=True)
for ax,cls,title in [(axes[0],'CPN_like','C  CPN (IT) target-projecting fMOST neurons'),(axes[1],'SCPN','D  SCPN (PT) target-projecting fMOST neurons')]:
    sub=long[long['class_coarse']==cls]; mat=sub.pivot_table(index='target_area',columns='source_group',values='fMOST_n',aggfunc='sum').fillna(0).reindex(index=TARGET_ORDER,columns=SOURCE_ORDER).fillna(0)
    v=mat.to_numpy(float); mx=v.max() if v.max()>0 else 1
    xs=np.repeat(np.arange(len(SOURCE_ORDER)),len(TARGET_ORDER)); ys=np.tile(np.arange(len(TARGET_ORDER)),len(SOURCE_ORDER)); vals=v.T.ravel(); ss=np.sqrt(vals/mx)*260+4
    ax.scatter(xs,ys,s=ss,color=CLS_COL[cls],alpha=.85,linewidths=.3,edgecolors='white')
    for i in range(len(TARGET_ORDER)):
        for j in range(len(SOURCE_ORDER)):
            val=int(v[i,j]);
            if val>0: ax.text(j,i,f'{val:,}',ha='center',va='center',fontsize=5.2,color='white' if val/mx>.55 else '#222222')
    ax.set_xticks(range(len(SOURCE_ORDER))); ax.set_xticklabels([SOURCE_LABEL[x] for x in SOURCE_ORDER],rotation=35,ha='right'); ax.set_yticks(range(len(TARGET_ORDER))); ax.set_yticklabels([TARGET_LABEL[t] for t in TARGET_ORDER]); ax.invert_yaxis(); ax.set_xlim(-.6,len(SOURCE_ORDER)-.4); ax.set_ylim(len(TARGET_ORDER)-.5,-.5); ax.set_title(title,loc='left',fontsize=8.2,fontweight='bold'); ax.set_xlabel('Cortical source group'); ax.tick_params(length=1.5,pad=2); ax.spines[['top','right','left','bottom']].set_visible(False)
axes[0].set_ylabel('Axon target region')
fig.tight_layout(); fig.savefig(os.path.join(OUT,'Figure1CD_fmost_target_source_dotmatrix.png'),dpi=600,bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Figure1CD_fmost_target_source_dotmatrix.pdf'),bbox_inches='tight'); plt.close(fig)
print('DONE fmost panels',OUT,flush=True)
print(piv.astype(int).to_string())
