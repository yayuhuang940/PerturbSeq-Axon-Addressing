# Figure 2 all-stage Stereo-seq overview for the 25 known wiring genes (E12.5, E14.5, E16.5, P1, P7, P14).
import os, sys
sys.path.insert(0, r'E:\User\文档\deepseek-harness\default-workspace\_work\pydeps')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
BASE=r'E:\User\文档\deepseek-harness\default-workspace\perturb_review_work'; OUT=os.path.join(BASE,'Figure2_validation_local')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.titlesize':9,'axes.labelsize':7.5,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'axes.linewidth':0.6,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
STAGES=['E12.5','E14.5','E16.5','P1','P7','P14']
genes='NFIB LHX2 AUTS2 TBR1 CDH2 RFX3 EPHB1 ANK3 CUX2 UNC5D RELN DCC RPH3A CDH13 CDH11 BCL11B PLXNA4 KIRREL3 CNTNAP2 NR2F1 ADCY1 FEZF2 NEO1 NTRK3 PRICKLE1'.split()
GOI={'CPN_like':['LHX2','AUTS2','RFX3','CUX2','UNC5D','DCC','PLXNA4','NR2F1','NEO1'],'CThPN':['NFIB','TBR1','CDH2','EPHB1','ANK3','RPH3A','CDH11','ADCY1','NTRK3','PRICKLE1'],'SCPN':['RELN','CDH13','BCL11B','KIRREL3','CNTNAP2','FEZF2']}
class_of={g:c for c,v in GOI.items() for g in v}; class_order=['CPN_like','CThPN','SCPN']; class_col={'CPN_like':'#4C78A8','CThPN':'#F58518','SCPN':'#54A24B'}
def mask(st,z):
    if st=='E16.5':
        reg=z['region'].astype(str); return np.isin(reg,['Pall','Pall VZ'])
    if st in ('P1','P14'): return z['cortex_area'].astype(str)=='1'
    if st=='P7':
        a=z['annotation'].astype(str); return np.isin(a,['L1','L2/3','L4-R','L4-C','L5-R','L5-C','L6'])
    return z['region14'].astype(str)=='Cortex'
def load_stage(st):
    z=np.load(os.path.join(OUT,'stereo_'+st+'_25genes.npz'),allow_pickle=True); X=z['X']; m=mask(st,z); return X,m,z['coords']
means=[]; rests=[]; ns=[]; store={}
for st in STAGES:
    X,m,co=load_stage(st); store[st]=(X,m,co); mu=X[m].mean(0); mr=X[~m].mean(0); means.append(mu); rests.append(mr); ns.append(int(m.sum())); print(st,'cortex',int(m.sum()),'rest',int((~m).sum()),'mean',round(float(mu.mean()),2),flush=True)
M=pd.DataFrame(np.array(means).T,index=genes,columns=STAGES); R=pd.DataFrame(np.array(rests).T,index=genes,columns=STAGES); D=M-R; M.to_csv(os.path.join(OUT,'stereo_all6_cortex_mean.csv')); R.to_csv(os.path.join(OUT,'stereo_all6_noncortex_mean.csv')); D.to_csv(os.path.join(OUT,'stereo_all6_cortex_minus_noncortex.csv'))
# ---------- all-stage heatmap: mean expression + cortical enrichment ----------
def zs(df):
    a=df.to_numpy(float); m=a.mean(1,keepdims=True); s=a.std(1,keepdims=True)+1e-6; return np.clip((a-m)/s,-2,2)
Zm=zs(M); Zd=zs(D)
fig,axes=plt.subplots(1,2,figsize=(9.0,7.3),sharey=True,gridspec_kw={'wspace':.07}); ax0,ax1=axes
im0=ax0.imshow(Zm,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2,interpolation='nearest'); im1=ax1.imshow(Zd,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2,interpolation='nearest')
xlabels=[f'{st}\n(n={n:,})' for st,n in zip(STAGES,ns)]
for ax in [ax0,ax1]:
    ax.set_xticks(range(len(STAGES))); ax.set_xticklabels(xlabels,fontsize=6); ax.tick_params(length=1.5,pad=2); ax.axhline(8.5,color='white',lw=1.2); ax.axhline(18.5,color='white',lw=1.2); ax.spines[['top','right']].set_visible(False)
ax0.set_yticks(range(25)); ax0.set_yticklabels(genes,fontsize=7,style='italic')
for lab in ax0.get_yticklabels(): lab.set_color(class_col[class_of[lab.get_text()]])
ax0.set_title('Cortical mean expression\n(row z-score across stages)',loc='left',fontsize=9,fontweight='bold'); ax1.set_title('Cortical enrichment\n(cortex − non-cortex; row z-score)',loc='left',fontsize=9,fontweight='bold')
cb0=fig.colorbar(im0,ax=ax0,fraction=.04,pad=.02,shrink=.55); cb0.set_label('Row z-score',fontsize=6.5); cb0.ax.tick_params(labelsize=6)
cb1=fig.colorbar(im1,ax=ax1,fraction=.04,pad=.02,shrink=.55); cb1.set_label('Row z-score',fontsize=6.5); cb1.ax.tick_params(labelsize=6)
fig.suptitle('Stereo-seq all-stage expression of 25 known wiring genes (cortical spots)',x=.5,y=.99,fontsize=10.5,fontweight='bold')
fig.legend(handles=[Patch(facecolor=class_col[c],label=c) for c in class_order],loc='lower center',bbox_to_anchor=(.5,.015),ncol=3,frameon=False,fontsize=7)
fig.subplots_adjust(top=.88,bottom=.14,left=.13,right=.94)
fig.savefig(os.path.join(OUT,'Fig2C_stereo_all6_cortical_heatmap.png'),bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig2C_stereo_all6_cortical_heatmap.pdf'),bbox_inches='tight'); plt.close(fig)
# ---------- all-stage trajectories: cortex vs non-cortex ----------
fig,axes=plt.subplots(5,5,figsize=(13.4,9.8),sharex=True); axes=axes.ravel()
for ax,gene in zip(axes,genes):
    ax.plot(range(6),M.loc[gene],color='#C03D3D',marker='o',ms=2.4,lw=1.2,label='Cortex')
    ax.plot(range(6),R.loc[gene],color='#777777',marker='s',ms=2.0,lw=1.0,ls='--',label='Non-cortex')
    ax.set_title(f'{gene}  ({class_of[gene]})',loc='left',fontsize=8,style='italic',pad=2); ax.set_xlim(-.25,5.25); ax.tick_params(length=2,pad=1.5); ax.spines[['top','right']].set_visible(False); ax.grid(axis='y',color='#ececec',lw=.4); ax.set_axisbelow(True)
    ax.set_xticks(range(6)); ax.set_xticklabels(STAGES,fontsize=5.4,rotation=40,ha='right')
for ax in axes[-5:]: ax.set_xlabel('Stereo-seq stage',fontsize=6.5)
for ax in axes[::5]: ax.set_ylabel('Mean log expr',fontsize=6.5)
h,l=axes[0].get_legend_handles_labels(); fig.legend(h,l,loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.5,.952),fontsize=7.5)
fig.suptitle('Stereo-seq developmental trajectories of the 25 known wiring genes (cortex vs non-cortex)',fontsize=10.5,fontweight='bold',y=.995)
fig.tight_layout(rect=[0,0,1,.925]); fig.savefig(os.path.join(OUT,'Fig2D_stereo_all6_trajectories.png'),bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig2D_stereo_all6_trajectories.pdf'),bbox_inches='tight'); plt.close(fig)
# ---------- all-stage spatial maps: representative genes x six stages ----------
mapgenes=['DCC','PLXNA4','NFIB','EPHB1','RELN','BCL11B']
fig,axes=plt.subplots(len(mapgenes),len(STAGES),figsize=(11.2,9.6)); fig.patch.set_facecolor('white')
for j,st in enumerate(STAGES):
    X,m,co=store[st]
    for i,gene in enumerate(mapgenes):
        ax=axes[i,j]; g=genes.index(gene); vals=X[m,g]; q99=np.quantile(vals,.99); rel=np.clip(vals/max(q99,1e-6),0,1)
        ax.scatter(co[:,0],co[:,1],s=.10,c='#D9D9D9',linewidths=0,rasterized=True,alpha=.65)
        ss=1.05 if st in ('E12.5','E14.5') else (.42 if st in ('E16.5','P1') else .30)
        sc=ax.scatter(co[m,0],co[m,1],s=ss,c=rel,cmap='Reds',vmin=0,vmax=1,linewidths=0,rasterized=True)
        ax.set_aspect('equal'); ax.axis('off')
        if i==0: ax.set_title(f'{st}\n(n={int(m.sum()):,})',fontsize=7.6,fontweight='bold',pad=3)
        if j==0: ax.text(-.03,.5,gene,transform=ax.transAxes,ha='right',va='center',fontsize=8,style='italic',fontweight='bold')
cax=fig.add_axes([.92,.14,.014,.12]); cb=fig.colorbar(sc,cax=cax); cb.set_label('Within-stage relative expression (per-gene 0–99th pct)',fontsize=6.5); cb.ax.tick_params(labelsize=5.8)
fig.suptitle('Stereo-seq spatial expression across all six stages: representative known wiring genes',fontsize=10.4,fontweight='bold',y=.992)
fig.text(.5,.012,'Colored spots: cortical spots used for quantification (E12.5/E14.5 region_14=Cortex; E16.5 Pall+Pall VZ; P1/P14 cortex_area=1; P7 cortical layers L1–L6); other spots gray. Per-gene, per-stage color scaling.',ha='center',fontsize=5.9,color='#555555')
fig.subplots_adjust(left=.08,right=.90,top=.94,bottom=.035,hspace=.23,wspace=.02)
fig.savefig(os.path.join(OUT,'Fig2E_stereo_all6_spatial_maps_representative_genes.png'),bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig2E_stereo_all6_spatial_maps_representative_genes.pdf'),bbox_inches='tight'); plt.close(fig)
print('DONE_ALLSTAGE_PLOTS',flush=True)
