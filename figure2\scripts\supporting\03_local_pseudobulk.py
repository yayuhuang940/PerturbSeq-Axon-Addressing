# Figure 2 local draft: single-cell-derived pseudobulk validation of the 25 known wiring/SFARI/GO_AXON genes.
import os, sys
sys.path.insert(0, r'E:\User\文档\deepseek-harness\default-workspace\_work\pydeps')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
BASE=r'E:\User\文档\deepseek-harness\default-workspace\perturb_review_work'; IN=os.path.join(BASE,'discovery_inputs'); OUT=os.path.join(BASE,'Figure2_validation_local'); os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.titlesize':8.8,'axes.labelsize':7.5,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'axes.linewidth':0.6,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
# ---------- genes / groups ----------
GOI={'CPN_like':['LHX2','AUTS2','RFX3','CUX2','UNC5D','DCC','PLXNA4','NR2F1','NEO1'],
     'CThPN':['NFIB','TBR1','CDH2','EPHB1','ANK3','RPH3A','CDH11','ADCY1','NTRK3','PRICKLE1'],
     'SCPN':['RELN','CDH13','BCL11B','KIRREL3','CNTNAP2','FEZF2']}
allgenes=[g for v in GOI.values() for g in v]; assert len(allgenes)==25
class_order=['CPN_like','CThPN','SCPN']; ds_order=['PFC_lab_v2','S1_2021','VIS_2025']; ds_label={'PFC_lab_v2':'PFC','S1_2021':'SSp','VIS_2025':'VIS'}; age_order=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; age_short={'E10.5-E15.5':'E10.5–15.5','E16-E18.5':'E16–18.5','P0-P2':'P0–2','P3-P7':'P3–7','P8-P12':'P8–12','P13-P28':'P13–28','Adult':'Adult'}
g=pd.read_csv(os.path.join(IN,'pseudobulk_group_summary_projection.csv')); g=g[g['class_projection'].isin(class_order)].copy(); g['class_projection']=pd.Categorical(g['class_projection'],class_order,ordered=True); g['dataset']=pd.Categorical(g['dataset'],ds_order,ordered=True); g['age_group']=pd.Categorical(g['age_group'],age_order,ordered=True); g=g.sort_values(['class_projection','dataset','age_group']).reset_index(drop=True)
mat=pd.read_csv(os.path.join(IN,'pseudobulk_logexpr_projection_mean.csv.gz')); gkeys=set(mat['group_id']); g=g[g['group_id'].isin(gkeys)].reset_index(drop=True); mat=mat.set_index('group_id'); gcol={c.upper():c for c in mat.columns}; missing=[x for x in allgenes if x.upper() not in gcol]; print('groups',g.shape,'missing genes',missing); assert not missing
X=np.vstack([mat.loc[g.loc[i,'group_id'],[gcol[x.upper()] for x in allgenes]].to_numpy(float) for i in range(len(g))]) # groups x genes
# ---------- Fig2A heatmap ----------
Z=(X-X.mean(0,keepdims=True))/X.std(0,keepdims=True); Z=np.clip(Z.T,-2,2) # genes x groups
fig=plt.figure(figsize=(14.2,7.0)); gs=fig.add_gridspec(3,1,height_ratios=[.07,.07,1],hspace=.04)
axc=fig.add_subplot(gs[0]); axd=fig.add_subplot(gs[1]); ax=fig.add_subplot(gs[2])
class_cmap=ListedColormap(['#4C78A8','#F58518','#54A24B']); ds_cmap=ListedColormap(['#7B3294','#008837','#E08214'])
cc=np.array([class_order.index(c) for c in g['class_projection']]).reshape(1,-1); dd=np.array([ds_order.index(d) for d in g['dataset']]).reshape(1,-1)
axc.imshow(cc,aspect='auto',cmap=class_cmap); axc.set_xticks([]); axc.set_yticks([0]); axc.set_yticklabels(['class'],fontsize=6,rotation=0); axc.tick_params(length=0,pad=2)
axd.imshow(dd,aspect='auto',cmap=ds_cmap); axd.set_xticks([]); axd.set_yticks([0]); axd.set_yticklabels(['region'],fontsize=6); axd.tick_params(length=0,pad=2)
im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2,interpolation='nearest')
ax.set_yticks(range(len(allgenes))); ax.set_yticklabels(allgenes,fontsize=7,style='italic'); ax.set_xticks(range(len(g))); ax.set_xticklabels([age_short[a] for a in g['age_group']],rotation=90,fontsize=5.4)
# separators
for j in range(1,len(g)):
    if g.loc[j,'class_projection']!=g.loc[j-1,'class_projection'] or g.loc[j,'dataset']!=g.loc[j-1,'dataset']: ax.axvline(j-.5,color='#333333',lw=.55)
for j in range(1,len(g)):
    if g.loc[j,'dataset']!=g.loc[j-1,'dataset']: axc.axvline(j-.5,color='white',lw=.8); axd.axvline(j-.5,color='white',lw=.8)
ax.tick_params(length=1.5,pad=1.5); axc.tick_params(length=0); axd.tick_params(length=0)
fig.suptitle('25 known wiring / SFARI core genes: developmental expression across regions and projection classes',x=.5,y=.985,ha='center',fontsize=10.2,fontweight='bold')
cb=fig.colorbar(im,ax=[axc,axd,ax],fraction=.015,pad=.012,shrink=.78); cb.set_label('Mean expression (row z-score)',fontsize=7); cb.ax.tick_params(labelsize=6)
handles=[Patch(facecolor=['#4C78A8','#F58518','#54A24B'][i],label=class_order[i]) for i in range(3)]+[Patch(facecolor=['#7B3294','#008837','#E08214'][i],label=ds_label[ds_order[i]]) for i in range(3)]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.015),ncol=6,frameon=False,fontsize=6.4,handlelength=.9,columnspacing=1.0)
fig.subplots_adjust(top=.88,bottom=.17)
fig.savefig(os.path.join(OUT,'Fig2A_25genes_singlecell_region_age_class_heatmap.png'),dpi=600,bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig2A_25genes_singlecell_region_age_class_heatmap.pdf'),bbox_inches='tight'); plt.close(fig)
# ---------- Fig2B small multiples: best class region x age ----------
meta=pd.read_csv(os.path.join(BASE,'SFARI_intersection','SFARI_GO_AXON_25_genes.csv')); best={r.SFARI_gene:r.dev_best_class for _,r in meta.iterrows()}
M=mat[[gcol[x.upper()] for x in allgenes]].copy(); M['group_id']=M.index; M=M.reset_index(drop=True)
mg=g.merge(M.reset_index().rename(columns={gcol[x.upper()]:x for x in allgenes}),on='group_id',how='left')
fig,axes=plt.subplots(5,5,figsize=(13.4,9.8),sharex=True,sharey=False); axes=axes.ravel(); ds_colors={'PFC_lab_v2':'#4C78A8','S1_2021':'#54A24B','VIS_2025':'#F58518'}
for ax,gene in zip(axes,allgenes):
    bc=best[gene]; sub=mg[mg['class_projection']==bc]
    for ds in ds_order:
        ss=sub[sub['dataset']==ds].sort_values('age_group'); xx=[age_order.index(a) for a in ss['age_group']]; yy=ss[gene].to_numpy(float)
        ax.plot(xx,yy,marker='o',ms=2.4,lw=1.1,color=ds_colors[ds],label=ds_label[ds])
    ax.set_title(f'{gene}  ({bc})',loc='left',fontsize=8.0,style='italic',pad=2); ax.set_xlim(-.3,6.3); ax.tick_params(length=2,pad=1.5); ax.spines[['top','right']].set_visible(False); ax.grid(axis='y',color='#ececec',lw=.4); ax.set_axisbelow(True)
    ax.set_xticks(range(7)); ax.set_xticklabels([age_short[a] for a in age_order],fontsize=5.1,rotation=40,ha='right')
for ax in axes[-5:]: ax.set_xlabel('Age',fontsize=6.5)
for ax in axes[::5]: ax.set_ylabel('Mean log expr',fontsize=6.5)
h,l=axes[0].get_legend_handles_labels(); fig.legend(h,l,loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,.955),fontsize=7.5,title='Region',title_fontsize=7)
fig.suptitle('Developmental trajectories of the 25 known wiring genes (best projection class)',fontsize=10.5,fontweight='bold',y=.995)
fig.tight_layout(rect=[0,0,1,.925]); fig.savefig(os.path.join(OUT,'Fig2B_25genes_region_age_trajectories.png'),dpi=600,bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig2B_25genes_region_age_trajectories.pdf'),bbox_inches='tight'); plt.close(fig)
print('DONE Fig2A/2B',OUT,flush=True)
