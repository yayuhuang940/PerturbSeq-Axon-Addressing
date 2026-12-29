# Publication-quality re-plot of developmental discovery figures Fig08-Fig10.
import os, numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from sklearn.cluster import KMeans

BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery'
DATA=os.path.join(BASE,'data'); RES=os.path.join(BASE,'results'); FIG=os.path.join(BASE,'figures_publication')
os.makedirs(FIG,exist_ok=True)
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']
AGEAB=['E10.5–15.5','E16–18.5','P0–2','P3–7','P8–12','P13–28','Adult']
CLS=['CPN_like','SCPN','CThPN']; DS=['S1_2021','PFC_lab_v2','VIS_2025']; DSAB={'S1_2021':'SSp','PFC_lab_v2':'PFC','VIS_2025':'VIS'}
CLSCOL={'CPN_like':'#B2182B','SCPN':'#E08214','CThPN':'#2166AC'}; DSCOL={'S1_2021':'#9E9E9E','PFC_lab_v2':'#4D4D4D','VIS_2025':'#878787'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'axes.linewidth':0.6,'xtick.major.width':0.5,'ytick.major.width':0.5,'xtick.major.size':2.2,'ytick.major.size':2.2,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
BAD=r'^(Rps|Rpl|mt-|Gm\d|Xist|Tsix|Ddx3y|Eif2s3y|Uty|Kdm5d)'
def is_bad(s): return pd.Series(s).str.match(BAD).values | pd.Series(s).isin(['Actb','Gapdh','Malat1']).values
def panel(ax,letter,x=-0.12,y=1.05):
    ax.text(x,y,letter,transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left',clip_on=False)
def save(fig,name):
    fig.savefig(os.path.join(FIG,name+'.png'),dpi=600,bbox_inches='tight')
    fig.savefig(os.path.join(FIG,name+'.pdf'),bbox_inches='tight')
    plt.close(fig)
# ---------- load canonical data ----------
meta=pd.read_csv(os.path.join(DATA,'discovery_sample_info.csv'))
Mdf=pd.read_csv(os.path.join(DATA,'discovery_matrix_logexpr.csv.gz')); genes=Mdf.columns.to_numpy(); M=Mdf.to_numpy(float); del Mdf
meta['age_group']=pd.Categorical(meta['age_group'],categories=AGE,ordered=True); meta['class_projection']=pd.Categorical(meta['class_projection'],categories=CLS,ordered=True); meta['dataset']=pd.Categorical(meta['dataset'],categories=DS,ordered=True)
# class -> dataset -> age column order (for the two heatmaps)
oc=meta.assign(_i=np.arange(len(meta))).sort_values(['class_projection','dataset','age_group']).index.to_numpy(); mc=meta.loc[oc].reset_index(drop=True); Mc=M[oc]
deg=pd.read_csv(os.path.join(RES,'A_deg_class_age_stats.csv'))
# programs: top10 positive class-enriched genes, same rule as discovery (FDR, beta; blacklisted excluded)
program={}
for c in CLS:
    x=deg[(deg[f'beta_{c}']>0)&(~is_bad(deg['gene']))].sort_values([f'fdr_{c}',f'beta_{c}'],ascending=[True,False])
    program[c]=x['gene'].head(10).tolist()
# ============ Fig08a ============
fig,axs=plt.subplots(1,3,figsize=(9.0,2.9))
for i,(ax,c) in enumerate(zip(axs,CLS)):
    x=deg[f'beta_{c}'].values; fdr=deg[f'fdr_{c}'].values; y=-np.log10(np.maximum(fdr,1e-300)); sig=fdr<0.05
    ax.scatter(x[~sig],y[~sig],s=3,c='#C9C9C9',alpha=.55,linewidths=0,rasterized=True)
    ax.scatter(x[sig&(x>0)],y[sig&(x>0)],s=4.5,c='#B2182B',alpha=.72,linewidths=0,rasterized=True)
    ax.scatter(x[sig&(x<0)],y[sig&(x<0)],s=4.5,c='#4393C3',alpha=.65,linewidths=0,rasterized=True)
    ax.axhline(-np.log10(0.05),color='#333333',ls='--',lw=.6); ax.axvline(0,color='#777777',lw=.5)
    d=deg[~is_bad(deg['gene'])].copy(); d['_sc']=(-np.log10(np.maximum(d[f'fdr_{c}'],1e-300)))*np.sign(d[f'beta_{c}'])*np.abs(d[f'beta_{c}'])**0.5
    ax.margins(x=.12)
    for k,(_,r) in enumerate(d.sort_values('_sc',ascending=False).head(6).iterrows()):
        ax.annotate(r['gene'],(r[f'beta_{c}'],-np.log10(max(r[f'fdr_{c}'],1e-300))),fontsize=5.5,xytext=(3,3 if k%2==0 else -8),textcoords='offset points',clip_on=False)
    ax.set_title(c,fontweight='bold'); ax.set_xlabel('Class effect (log-normalized)'); 
    if i==0: ax.set_ylabel('−log$_{10}$ FDR')
    ax.text(0.02,0.97,f'{int((sig&(x>0)).sum())} positive\n{int((sig&(x<0)).sum())} negative',transform=ax.transAxes,va='top',fontsize=5.5,color='#333333')
    panel(ax,'ABC'[i],x=-0.16,y=1.06)
h=[plt.Line2D([0],[0],marker='o',ls='',markersize=4,markerfacecolor='#B2182B',markeredgewidth=0,label='Positive, FDR < 0.05'),plt.Line2D([0],[0],marker='o',ls='',markersize=4,markerfacecolor='#4393C3',markeredgewidth=0,label='Negative, FDR < 0.05'),plt.Line2D([0],[0],marker='o',ls='',markersize=4,markerfacecolor='#C9C9C9',markeredgewidth=0,label='Not significant')]
fig.legend(handles=h,loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,-.015),fontsize=6)
fig.suptitle('Projection-class differential programs (43 pseudobulk groups; adjusted for age and dataset)',fontsize=8.5,y=1.04)
fig.tight_layout(); save(fig,'Fig08a_DEG_volcano_class')
# ============ Fig08b ============
rows=sum([program[c] for c in CLS],[]); gidx=[list(genes).index(g) for g in rows]; Z=Mc[:,gidx].T; Z=(Z-Z.mean(1,keepdims=True))/(Z.std(1,keepdims=True)+1e-9)
fig,ax=plt.subplots(figsize=(9.0,8.1)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2,interpolation='nearest')
ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows,fontsize=5.7)
ax.set_xticks(range(len(mc))); ax.set_xticklabels([DSAB[d]+' '+AGEAB[AGE.index(a)] for d,a in zip(mc['dataset'].astype(str),mc['age_group'].astype(str))],rotation=90,fontsize=4.6)
# class bar above
axb=ax.inset_axes([0,1.008,1,0.028],transform=ax.transAxes)
for j,c in enumerate(CLS):
    ii=np.where(mc['class_projection'].astype(str).values==c)[0]; axb.add_patch(Rectangle((ii.min()-.5,0),len(ii),1,color=CLSCOL[c],linewidth=0)); axb.text(ii.mean(),.5,c,ha='center',va='center',fontsize=6.5,color='white',fontweight='bold')
axb.set_xlim(-.5,len(mc)-.5); axb.set_ylim(0,1); axb.axis('off')
# separators and row-block labels
for j in range(3):
    lo,hi=j*10,j*10+9
    if j>0: ax.axhline(lo-.5,color='black',lw=.8)
    ax.text(len(mc)+.4, (lo+hi)/2, ['CPN_like top 10','SCPN top 10','CThPN top 10'][j], va='center',ha='left',fontsize=6.2,fontweight='bold',color=CLSCOL[CLS[j]])
for j,c in enumerate(CLS):
    ii=np.where(mc['class_projection'].astype(str).values==c)[0]; 
    if j>0: ax.axvline(ii.min()-.5,color='black',lw=.8)
    for ds in DS:
        jj=ii[mc['dataset'].astype(str).values[ii]==ds]
        if len(jj)>1: ax.axvline(jj.min()-.5,color='white',lw=.5)
ax.set_xlim(-.5,len(mc)-.5); ax.set_ylim(len(rows)-.5,-.5); ax.set_xlabel('Pseudobulk group (projection class → dataset → age)'); ax.set_ylabel('Top class-enriched genes')
ax.set_title('Top 10 class-enriched genes per projection class (row z-score)',fontsize=8.5,pad=24)
cb=fig.colorbar(im,ax=ax,fraction=.022,pad=.14); cb.set_label('Row z-score',fontsize=7); cb.ax.tick_params(labelsize=6)
save(fig,'Fig08b_DEG_class_program_heatmap')
# ============ Fig08c ============
minf=deg[[f'int_fdr_{c}' for c in CLS]].min(axis=1).values
int_top=deg.assign(score=deg['max_abs_int'].values*np.maximum(-np.log10(np.maximum(minf,1e-300)),1)).sort_values('score',ascending=False); int_top=int_top[~is_bad(int_top['gene'])].head(12)
fig,axs=plt.subplots(3,4,figsize=(8.4,6.2),sharex=True,sharey=False); x=np.arange(len(AGE))
for k,(ax,g) in enumerate(zip(axs.ravel(),int_top['gene'])):
    gi=list(genes).index(g); vals=[]
    for c in CLS:
        vv=[M[(meta['class_projection'].astype(str).values==c)&(meta['age_group'].astype(str).values==a),gi].mean() if ((meta['class_projection'].astype(str).values==c)&(meta['age_group'].astype(str).values==a)).any() else np.nan for a in AGE]; vals.append(vv)
    allv=np.concatenate(vals); mu=np.nanmean(allv); sd=np.nanstd(allv)+1e-9
    for c,vv in zip(CLS,vals): ax.plot(x,(np.array(vv)-mu)/sd,marker='o',ms=2.8,lw=1.1,color=CLSCOL[c],label=c)
    ax.set_title(g,fontsize=8,fontweight='bold'); ax.axhline(0,color='#d9d9d9',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=55,ha='right',fontsize=5.5); ax.tick_params(axis='y',labelsize=5.5); panel(ax,'ABCDEFGHIJKL'[k],x=-0.16,y=1.05)
handles=[plt.Line2D([0],[0],color=CLSCOL[c],marker='o',ms=3,lw=1.1,label=c) for c in CLS]
fig.legend(handles=handles,loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,.995),fontsize=6.5)
fig.suptitle('Age × class interaction: class-divergent developmental trajectories',y=1.035,fontsize=8.5)
fig.tight_layout(); save(fig,'Fig08c_age_class_interaction')
# ============ Fig09a ============
sg=pd.read_csv(os.path.join(RES,'B_sharegene_membership.csv')); patterns=[100,10,1,110,101,11,111]; plab=['SSp only','PFC only','VIS only','SSp+PFC','SSp+VIS','PFC+VIS','All 3']
fig,axs=plt.subplots(1,3,figsize=(8.0,2.9),sharey=True)
for i,(ax,c) in enumerate(zip(axs,CLS)):
    xx=sg[sg['class']==c]; counts=[int((xx['pattern']==p).sum()) for p in patterns]; cols=['#BDBDBD']*3+['#92C5DE']*3+['#2166AC']; ax.bar(range(7),counts,color=cols); ax.set_xticks(range(7)); ax.set_xticklabels(plab,rotation=35,ha='right',fontsize=5.5); ax.set_title(c,fontweight='bold')
    for k,v in enumerate(counts): ax.text(k,v+max(counts)*.012,str(v),ha='center',fontsize=5.5)
    if i==0: ax.set_ylabel('Number of genes')
    panel(ax,'ABC'[i],x=-0.15,y=1.05)
h=[plt.Rectangle((0,0),1,1,color=c) for c in ['#BDBDBD','#92C5DE','#2166AC']]
fig.legend(h,['1 dataset','2 datasets','3 datasets'],loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,-.02),fontsize=6)
fig.suptitle('Sharegene: overlap of top-200 class-enriched genes across datasets',fontsize=8.5,y=1.04); fig.tight_layout(); save(fig,'Fig09a_sharegene_overlap')
# ============ Fig09b ============
core=[]
for c in CLS:
    xx=sg[(sg['class']==c)&(sg['n_ds']>=2)].sort_values('n_ds',ascending=False).drop_duplicates('gene').head(15); core+=xx['gene'].tolist()
gidx=[list(genes).index(g) for g in core]; Z=Mc[:,gidx].T; Z=(Z-Z.mean(1,keepdims=True))/(Z.std(1,keepdims=True)+1e-9)
fig,ax=plt.subplots(figsize=(9.0,9.2)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2,interpolation='nearest'); ax.set_yticks(range(len(core))); ax.set_yticklabels(core,fontsize=5.7); ax.set_xticks(range(len(mc))); ax.set_xticklabels([DSAB[d]+' '+AGEAB[AGE.index(a)] for d,a in zip(mc['dataset'].astype(str),mc['age_group'].astype(str))],rotation=90,fontsize=4.6)
axb=ax.inset_axes([0,1.008,1,0.024],transform=ax.transAxes)
for c in CLS:
    ii=np.where(mc['class_projection'].astype(str).values==c)[0]; axb.add_patch(Rectangle((ii.min()-.5,0),len(ii),1,color=CLSCOL[c],linewidth=0)); axb.text(ii.mean(),.5,c,ha='center',va='center',fontsize=6.1,color='white',fontweight='bold')
axb.set_xlim(-.5,len(mc)-.5); axb.set_ylim(0,1); axb.axis('off')
# row block boundaries based on gene class origin (we know 15 per class; duplicates can shift; mark by gene order)
for j in range(1,3): ax.axhline(j*15-.5,color='black',lw=.8)
for j,c in enumerate(CLS):
    ii=np.where(mc['class_projection'].astype(str).values==c)[0]
    if j>0: ax.axvline(ii.min()-.5,color='black',lw=.8)
    for ds in DS:
        jj=ii[mc['dataset'].astype(str).values[ii]==ds]
        if len(jj)>1: ax.axvline(jj.min()-.5,color='white',lw=.5)
ax.set_xlim(-.5,len(mc)-.5); ax.set_ylim(len(core)-.5,-.5); ax.set_ylabel('Cross-dataset core class genes'); ax.set_xlabel('Pseudobulk group (projection class → dataset → age)'); ax.set_title('Top 15 cross-dataset shared class genes per class (≥2 datasets; row z-score)',fontsize=8.5,pad=24); cb=fig.colorbar(im,ax=ax,fraction=.022,pad=.12); cb.set_label('Row z-score',fontsize=7); cb.ax.tick_params(labelsize=6); save(fig,'Fig09b_sharegene_core_heatmap')
# ============ Fig09c ============
sh=pd.read_csv(os.path.join(RES,'B_sharegene_gene_summary.csv')); counts=[int((sh['share_n_classes_core'].fillna(0)==k).sum()) for k in [1,2,3]]; n0=int((sh['share_n_classes_core'].fillna(0)==0).sum())
fig,ax=plt.subplots(figsize=(4.2,3.2)); ax.bar(range(3),counts,color=['#92C5DE','#2166AC','#053061']); ax.set_xticks(range(3)); ax.set_xticklabels(['1 class','2 classes','3 classes']); ax.set_xlabel('Number of projection classes in which gene is core'); ax.set_ylabel('Number of genes'); ax.set_title('Cross-class sharing of core genes',fontsize=8,fontweight='bold'); 
for i,v in enumerate(counts): ax.text(i,v+max(counts)*.02,str(v),ha='center',fontsize=6.5)
ax.text(.02,-.24,f'{n0:,} genes are not core in any class (not shown)',transform=ax.transAxes,fontsize=5.6,color='#555555')
fig.tight_layout(); save(fig,'Fig09c_sharegene_class_sharing')
# ============ Fig10a ============
# recompute residual profiles exactly as discovery (for display only)
dd=pd.get_dummies(meta['class_projection'],drop_first=True); ds=pd.get_dummies(meta['dataset'],drop_first=True); D=np.column_stack([np.ones(len(meta)),np.asarray(dd,float),np.asarray(ds,float)]); B=np.linalg.lstsq(D,M,rcond=None)[0]; R=M-D@B
prof=np.vstack([R[meta['age_group'].astype(str).values==a].mean(0) for a in AGE]).T; pz=(prof-prof.mean(1,keepdims=True))/(prof.std(1,keepdims=True)+1e-9)
tmod=pd.read_csv(os.path.join(RES,'D_temporal_gene_modules.csv')); tgenes=pd.read_csv(os.path.join(RES,'D_temporal_module_top_genes.csv')); mods=['T1_early','T2_early-mid','T3_mid','T4_mid-late','T5_late']
topmods={m:list(tgenes.loc[tgenes['module']==m,'top25_genes'].iloc[0].split(';'))[:10] for m in mods}; rows=sum([topmods[m] for m in mods],[]); raws=[]; rowmod=[]; 
for m in mods:
    for g in topmods[m]: raws.append(list(genes).index(g)); rowmod.append(m)
Z=pz[raws]; Z=(Z-Z.mean(1,keepdims=True))/(Z.std(1,keepdims=True)+1e-9)
fig,ax=plt.subplots(figsize=(6.8,7.0)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2,interpolation='nearest'); ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows,fontsize=5.2); ax.set_xticks(range(len(AGE))); ax.set_xticklabels(AGEAB,rotation=40,ha='right',fontsize=6.2)
for j,m in enumerate(mods): ax.axhline(j*10-.5,color='black',lw=.8); ax.text(len(AGE)-.3,j*10+4.5,m,ha='left',va='center',fontsize=6.2,fontweight='bold',color=['#2166AC','#1B7837','#B2182B','#E08214','#762A83'][j])
ax.set_ylim(len(rows)-.5,-.5); ax.set_xlim(-.5,len(AGE)-.5); ax.set_title('Temporal modules: top age-associated genes',fontsize=8.5); cb=fig.colorbar(im,ax=ax,fraction=.035,pad=.15); cb.set_label('Mean residual z-score',fontsize=7); cb.ax.tick_params(labelsize=6); save(fig,'Fig10a_temporal_module_heatmap')
# ============ Fig10b ============
mp=pd.read_csv(os.path.join(RES,'D_temporal_module_profiles.csv'),index_col=0); fig,ax=plt.subplots(figsize=(5.8,3.6)); x=np.arange(len(AGE)); cols=['#2166AC','#1B7837','#B2182B','#E08214','#762A83']; sizes={m:int((tmod['temporal_module']==m).sum()) for m in mods}
for m,col in zip(mods,cols): ax.plot(x,mp[m].values,marker='o',ms=3.2,lw=1.4,color=col,label=f'{m} (n={sizes[m]})'); ax.fill_between(x,mp[m].values,0,color=col,alpha=.07)
ax.axhline(0,color='#bdbdbd',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=40,ha='right',fontsize=6); ax.set_ylabel('Mean residual z-score'); ax.legend(frameon=False,fontsize=5.8,loc='center left',bbox_to_anchor=(1.01,.5)); ax.set_title('Temporal module trajectories (class- & dataset-adjusted)',fontsize=8.3); panel(ax,'A',x=-.12,y=1.06); save(fig,'Fig10b_temporal_module_curves')
# ============ Fig10c ============
fig,ax=plt.subplots(figsize=(5.8,3.6)); x=np.arange(len(AGE)); scores={}
for c in CLS:
    gi=[list(genes).index(g) for g in program[c]]; Z=M[:,gi]; Z=(Z-Z.mean(0))/(Z.std(0)+1e-9); sc=Z.mean(1); vv=[sc[(meta['class_projection'].astype(str).values==c)&(meta['age_group'].astype(str).values==a)].mean() if ((meta['class_projection'].astype(str).values==c)&(meta['age_group'].astype(str).values==a)).any() else np.nan for a in AGE]; ax.plot(x,vv,marker='o',ms=3.2,lw=1.4,color=CLSCOL[c],label=c)
ax.axhline(0,color='#bdbdbd',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=40,ha='right',fontsize=6); ax.set_ylabel('Mean class-program score (z)'); ax.legend(frameon=False,fontsize=6.5); ax.set_title('Projection-class program divergence across age',fontsize=8.3); panel(ax,'A',x=-.12,y=1.06); save(fig,'Fig10c_class_program_divergence')
# ============ Fig10d ============
at=deg[~is_bad(deg['gene'])].sort_values('age_partial_R2',ascending=False).head(9); fig,axs=plt.subplots(3,3,figsize=(8.0,6.0),sharex=True)
for k,(ax,g) in enumerate(zip(axs.ravel(),at['gene'])):
    gi=list(genes).index(g); vals=[]
    for c in CLS:
        vv=[M[(meta['class_projection'].astype(str).values==c)&(meta['age_group'].astype(str).values==a),gi].mean() if ((meta['class_projection'].astype(str).values==c)&(meta['age_group'].astype(str).values==a)).any() else np.nan for a in AGE]; vals.append(vv)
    allv=np.concatenate(vals); mu=np.nanmean(allv); sd=np.nanstd(allv)+1e-9
    for c,vv in zip(CLS,vals): ax.plot(x,(np.array(vv)-mu)/sd,marker='o',ms=2.8,lw=1.1,color=CLSCOL[c],label=c)
    ax.set_title(g,fontsize=7.8,fontweight='bold'); ax.axhline(0,color='#d9d9d9',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=55,ha='right',fontsize=5.5); ax.tick_params(axis='y',labelsize=5.5); panel(ax,'ABCDEFGHI'[k],x=-.16,y=1.05)
h=[plt.Line2D([0],[0],color=CLSCOL[c],marker='o',ms=3,lw=1.1,label=c) for c in CLS]; fig.legend(handles=h,loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,.995),fontsize=6.5); fig.suptitle('Top age-associated genes (partial R²): class trajectories',y=1.035,fontsize=8.5); fig.tight_layout(); save(fig,'Fig10d_top_age_genes')
print('DONE_ABC',flush=True)
