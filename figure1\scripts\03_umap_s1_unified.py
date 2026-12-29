# Cross-dataset cell-type harmonization: map VIS native labels to the S1_class developmental nomenclature used for PFC/SSp.
import os, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, anndata as ad
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import to_hex
B='/home/fanxiaoyu/perturb_address_mapping_2026-12-23'; D=os.path.join(B,'08_address_discovery'); FIG=os.path.join(D,'figures_publication')
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; AGEAB=['E10.5–15.5','E16–18.5','P0–2','P3–7','P8–12','P13–28','Adult']
AGEPAL={a:to_hex(plt.cm.viridis(i/6.0)) for i,a in enumerate(AGE)}
# Developmental class nomenclature used in PFC/SSp (S1_class)
S1_ORDER=['CPN','CPN23','CPN56','SCPN','CThPN','CR','Inhibitory','NearProjecting','IP','Neuroblast','Migrating_neurons','NSC','Astro','Oligo','Microglia','Endo','VLMC']
S1_COL={'CPN':'#1F78B4','CPN23':'#A6CEE3','CPN56':'#FF7F00','SCPN':'#E31A1C','CThPN':'#6A3D9A','CR':'#E7298A','Inhibitory':'#1B9E77','NearProjecting':'#66A61E','IP':'#BCBD22','Neuroblast':'#FDBF6F','Migrating_neurons':'#B15928','NSC':'#17BECF','Astro':'#B497D6','Oligo':'#7F7F7F','Microglia':'#252525','Endo':'#A6761D','VLMC':'#D95F02'}
# VIS native class_label → S1 developmental class; nonIT Glut and Vascular are split by subclass_label
VIS_CLASS_MAP={'IT Glut':'CPN','CTX-MGE GABA':'Inhibitory','CTX-CGE GABA':'Inhibitory','CNU-MGE GABA':'Inhibitory','CR Glut':'CR','Astro-Epen':'Astro','OPC-Oligo':'Oligo','Immune':'Microglia','IMN':'Migrating_neurons','RG':'NSC','Glioblast':'NSC','NEC':'NSC','IP':'IP'}
VIS_SUB_MAP={'L6 CT CTX Glut':'CThPN','L6b/CT ENT Glut':'CThPN','L6b CTX Glut':'CThPN','L5 ET CTX Glut':'SCPN','L5 NP CTX Glut':'NearProjecting','Endo NN':'Endo','VLMC NN':'VLMC','Peri NN':'VLMC','SMC NN':'VLMC','ABC NN':'VLMC'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.titlesize':8.2,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'axes.linewidth':0.6,'xtick.major.width':0.5,'ytick.major.width':0.5,'xtick.major.size':2,'ytick.major.size':2,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
def save(fig,name):
    fig.savefig(os.path.join(FIG,name+'.png'),dpi=600,bbox_inches='tight'); fig.savefig(os.path.join(FIG,name+'.pdf'),bbox_inches='tight'); plt.close(fig)
def scatter_umap(ax,xy,labels,pal,s=.34,alpha=.58,seed=11):
    rs=np.random.RandomState(seed); order=rs.permutation(len(xy)); cols=[pal.get(l,'#D9D9D9') for l in labels[order]]
    ax.scatter(xy[order,0],xy[order,1],c=cols,s=s,alpha=alpha,linewidths=0,rasterized=True)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2'); ax.set_aspect('equal',adjustable='datalim'); ax.set_facecolor('white')
def legend_ct(ax,labels,bbox=(1.01,.5),fontsize=5.9):
    h=[]
    for c in S1_ORDER:
        n=int(np.sum(labels==c))
        if n: h.append(Line2D([0],[0],marker='o',linestyle='',markersize=4.5,markerfacecolor=S1_COL[c],markeredgewidth=0,label=f'{c}  ({n:,})'))
    ax.legend(handles=h,loc='center left',bbox_to_anchor=bbox,frameon=False,fontsize=fontsize,handletextpad=.35,labelspacing=.40,title='Developmental cell type (S1_class)',title_fontsize=6.3)
def legend_age(ax,labels,bbox=(1.01,.5),fontsize=6.1):
    h=[]
    for a in AGE:
        n=int(np.sum(labels==a))
        if n: h.append(Line2D([0],[0],marker='o',linestyle='',markersize=4.8,markerfacecolor=AGEPAL[a],markeredgewidth=0,label=f'{AGEAB[AGE.index(a)]}  ({n:,})'))
    ax.legend(handles=h,loc='center left',bbox_to_anchor=bbox,frameon=False,fontsize=fontsize,handletextpad=.35,labelspacing=.45,title='Developmental age',title_fontsize=6.5)
# ---------- load data ----------
p=pd.read_csv(os.path.join(D,'data','UMAP_plot_PFC.csv')); s=pd.read_csv(os.path.join(D,'data','UMAP_plot_SSp.csv'))
assert p['S1_class'].notna().all() and s['S1_class'].notna().all()
p['unified']=p['S1_class'].astype(str); s['unified']=s['S1_class'].astype(str)
va=ad.read_h5ad(os.path.join(B,'07_three_cortex','results','VIS_metadata_UMAP_full.h5ad')); vo=va.obs.copy(); vu=np.asarray(va.obsm['global_umap'],dtype=float)
keep=vo['age_group'].astype(str).values!='Other'; vo=vo.loc[keep].copy(); vu=vu[keep]
vo['age_h']=vo['age_group'].astype(str).replace({'E11.5-E15.5':'E10.5-E15.5','E11-E15':'E10.5-E15.5'})
def vis_map(r):
    c=str(r['class_label']); sc=str(r['subclass_label'])
    if c=='nonIT Glut': return VIS_SUB_MAP.get(sc)
    if c=='Vascular': return VIS_SUB_MAP.get(sc)
    return VIS_CLASS_MAP.get(c)
vo['unified']=vo.apply(vis_map,axis=1)
assert vo['unified'].notna().all(), vo.loc[vo['unified'].isna(),['class_label','subclass_label']].drop_duplicates().to_string()
assert set(vo['age_h'].unique())<=set(AGE)
for nm,df in [('PFC',p),('SSp',s),('VIS',vo)]:
    print(nm,len(df),df['unified'].value_counts().reindex(S1_ORDER).dropna().astype(int).to_dict(),flush=True)
# ---------- crosswalk ----------
rows=[]
for ds,df in [('PFC',p),('SSp',s)]:
    for (native,uni),g in df.groupby(['S1_class','unified'],dropna=False):
        rows.append({'dataset':ds,'native_level':'S1_class','native_class_label':native,'native_subclass_label':'','unified_developmental_class':uni,'n_cells':int(len(g)),'mapping_note':'PFC/SSp keep native S1_class name; no change'})
for (cls,sub,uni),g in vo.groupby(['class_label','subclass_label','unified'],dropna=False):
    if str(cls)=='nonIT Glut': level='class_label -> subclass_label'; note='nonIT Glut split: L6 CT + L6b/CT -> CThPN; L5 ET -> SCPN; L5 NP -> NearProjecting'
    elif str(cls)=='Vascular': level='class_label -> subclass_label'; note='Vascular split: Endo NN -> Endo; VLMC/Peri/SMC/ABC -> VLMC'
    else: level='class_label'; note='native VIS class_label mapped to matching S1_class developmental name'
    rows.append({'dataset':'VIS','native_level':level,'native_class_label':str(cls),'native_subclass_label':str(sub),'unified_developmental_class':uni,'n_cells':int(len(g)),'mapping_note':note})
cw=pd.DataFrame(rows); cw['dataset']=pd.Categorical(cw['dataset'],categories=['PFC','SSp','VIS'],ordered=True); cw=cw.sort_values(['dataset','unified_developmental_class','native_class_label','native_subclass_label']).reset_index(drop=True)
cw.to_csv(os.path.join(D,'data','celltype_S1class_unified_crosswalk.csv'),index=False)
cnt=pd.DataFrame({nm:df['unified'].value_counts().reindex(S1_ORDER).fillna(0).astype(int) for nm,df in [('PFC',p),('SSp',s),('VIS',vo)]}); cnt['total_dataset']=cnt.sum(1); cnt.to_csv(os.path.join(D,'data','celltype_S1class_unified_counts_by_dataset.csv'))
print('crosswalk rows',len(cw),'classes',len(S1_ORDER),flush=True)
# ---------- per dataset combined + single unified celltype ----------
def make_ds(tag,xy,unified,age,figbase,ssize=.34):
    fig,ax=plt.subplots(figsize=(7.8,5.1)); scatter_umap(ax,xy,unified,S1_COL,s=ssize); legend_ct(ax,unified); ax.set_title(f'Developmental cell type: {tag}  (n = {len(xy):,} cells)',loc='left',fontsize=8.8,fontweight='bold'); save(fig,f'{figbase}a_{tag}_UMAP_S1class_unified_celltype')
    fig,axs=plt.subplots(1,2,figsize=(14.2,5.4)); ax=axs[0]; scatter_umap(ax,xy,unified,S1_COL,s=ssize); legend_ct(ax,unified,fontsize=5.6); ax.set_title(f'Developmental cell type: {tag}  (n = {len(xy):,})',loc='left',fontsize=8.8,fontweight='bold'); ax.text(-.08,1.03,'A',transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left')
    ax=axs[1]; scatter_umap(ax,xy,age,AGEPAL,s=ssize,alpha=.60); legend_age(ax,age); ax.set_title(f'Developmental age: {tag}',loc='left',fontsize=8.8,fontweight='bold'); ax.text(-.08,1.03,'B',transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left')
    fig.subplots_adjust(wspace=.66); save(fig,f'{figbase}_{tag}_UMAP_S1class_unified_celltype_age')
make_ds('PFC',p[['UMAP1','UMAP2']].to_numpy(float),p['unified'].astype(str).values,p['age_h'].astype(str).values,'Fig18')
make_ds('SSp',s[['UMAP1','UMAP2']].to_numpy(float),s['unified'].astype(str).values,s['age_h'].astype(str).values,'Fig19')
make_ds('VIS',vu,vo['unified'].astype(str).values,vo['age_h'].astype(str).values,'Fig20',ssize=.30)
# ---------- overview: 3 unified developmental-celltype UMAPs, shared legend ----------
fig,axs=plt.subplots(1,3,figsize=(16.5,5.1))
for k,(ax,tag,xy,lab) in enumerate(zip(axs,['PFC','SSp','VIS'],[p[['UMAP1','UMAP2']].to_numpy(float),s[['UMAP1','UMAP2']].to_numpy(float),vu],[p['unified'].astype(str).values,s['unified'].astype(str).values,vo['unified'].astype(str).values])):
    scatter_umap(ax,xy,lab,S1_COL,s=.30,alpha=.58); ax.set_title(f'{tag}  (n = {len(xy):,})',loc='left',fontsize=9,fontweight='bold'); ax.text(-.08,1.03,'ABC'[k],transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left')
h=[Line2D([0],[0],marker='o',linestyle='',markersize=5,markerfacecolor=S1_COL[c],markeredgewidth=0,label=c) for c in S1_ORDER]
fig.legend(handles=h,loc='lower center',ncol=5,frameon=False,fontsize=6.4,bbox_to_anchor=(.5,-.035),columnspacing=1.0,handletextpad=.4)
fig.subplots_adjust(wspace=.13,bottom=.28); save(fig,'Fig21_three_cortex_UMAP_S1class_unified_celltype_overview')
# ---------- composition bar ----------
frac=cnt[['PFC','SSp','VIS']].div(cnt[['PFC','SSp','VIS']].sum(0),axis=1)
fig,ax=plt.subplots(figsize=(8.8,3.1)); y=np.arange(3); left=np.zeros(3)
for c in S1_ORDER:
    vals=frac.loc[c].values; ax.barh(y,vals,left=left,color=S1_COL[c],height=.62,label=c); left+=vals
ax.set_yticks(y); ax.set_yticklabels([f'PFC (n={len(p):,})',f'SSp (n={len(s):,})',f'VIS (n={len(vo):,})']); ax.set_xlabel('Fraction of cells in dataset'); ax.set_xlim(0,1); ax.invert_yaxis(); ax.set_title('Developmental cell-type composition across datasets (S1_class unified)',fontsize=8.5,fontweight='bold'); ax.legend(bbox_to_anchor=(1.01,.5),loc='center left',frameon=False,fontsize=5.6,title='Developmental cell type',title_fontsize=6.4, ncol=1); fig.tight_layout(); save(fig,'Fig22_S1class_unified_celltype_composition')
print('DONE_S1_UNIFIED',flush=True)
