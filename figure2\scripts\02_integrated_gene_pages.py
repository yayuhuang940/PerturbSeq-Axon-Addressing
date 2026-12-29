# Figure 2 integrated per-gene pages: single-cell region x age + Stereo cortex vs non-cortex trajectory + Stereo spatial maps (all 6 stages).
# One page per gene, 25 pages total; per-page PNG/PDF + merged 25-page PDF.
import os, sys, shutil
sys.path.insert(0, r'E:\User\文档\deepseek-harness\default-workspace\_work\pydeps')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pypdf import PdfReader, PdfWriter
BASE=r'E:\User\文档\deepseek-harness\default-workspace\perturb_review_work'; SRC=os.path.join(BASE,'Figure2_validation_local'); OUT=os.path.join(BASE,'Figure2_integrated_gene_validation'); PAGEDIR=os.path.join(OUT,'pages'); DATADIR=os.path.join(OUT,'data')
for d in [OUT,PAGEDIR,DATADIR]: os.makedirs(d,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.titlesize':8.5,'axes.labelsize':7.5,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'axes.linewidth':0.6,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
# genes / annotations
meta=pd.read_csv(os.path.join(BASE,'SFARI_intersection','SFARI_GO_AXON_25_genes.csv')); meta=meta.drop_duplicates('SFARI_gene').set_index('SFARI_gene')
GOI={'CPN_like':['LHX2','AUTS2','RFX3','CUX2','UNC5D','DCC','PLXNA4','NR2F1','NEO1'],'CThPN':['NFIB','TBR1','CDH2','EPHB1','ANK3','RPH3A','CDH11','ADCY1','NTRK3','PRICKLE1'],'SCPN':['RELN','CDH13','BCL11B','KIRREL3','CNTNAP2','FEZF2']}
class_order=['CPN_like','CThPN','SCPN']; allgenes=[g for c in class_order for g in GOI[c]]; assert len(allgenes)==25
# age / stage orders
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; AGE_SHORT={'E10.5-E15.5':'E10.5–15.5','E16-E18.5':'E16–18.5','P0-P2':'P0–2','P3-P7':'P3–7','P8-P12':'P8–12','P13-P28':'P13–28','Adult':'Adult'}
STAGES=['E12.5','E14.5','E16.5','P1','P7','P14']; DS=['PFC_lab_v2','S1_2021','VIS_2025']; DS_LABEL={'PFC_lab_v2':'PFC','S1_2021':'SSp','VIS_2025':'VIS'}; DS_COL={'PFC_lab_v2':'#4C78A8','S1_2021':'#54A24B','VIS_2025':'#F58518'}
# single-cell pseudobulk
g=pd.read_csv(os.path.join(BASE,'discovery_inputs','pseudobulk_group_summary_projection.csv')); g=g[g['class_projection'].isin(class_order)].copy(); mat=pd.read_csv(os.path.join(BASE,'discovery_inputs','pseudobulk_logexpr_projection_mean.csv.gz')); g=g[g['group_id'].isin(set(mat['group_id']))].copy(); mat=mat.set_index('group_id'); gcol={c.upper():c for c in mat.columns}
# stereo trajectory tables
M=pd.read_csv(os.path.join(SRC,'stereo_all6_cortex_mean.csv'),index_col=0); R=pd.read_csv(os.path.join(SRC,'stereo_all6_noncortex_mean.csv'),index_col=0); M.columns=STAGES; R.columns=STAGES
# stereo extracted maps
def mask(st,z):
    if st=='E16.5':
        reg=z['region'].astype(str); return np.isin(reg,['Pall','Pall VZ'])
    if st in ('P1','P14'): return z['cortex_area'].astype(str)=='1'
    if st=='P7':
        a=z['annotation'].astype(str); return np.isin(a,['L1','L2/3','L4-R','L4-C','L5-R','L5-C','L6'])
    return z['region14'].astype(str)=='Cortex'
store={}
for st in STAGES:
    z=np.load(os.path.join(SRC,'stereo_'+st+'_25genes.npz'),allow_pickle=True); store[st]=(z['X'],mask(st,z),z['coords'])
print('data loaded',len(allgenes),len(STAGES),flush=True)
def page(gene,page_no):
    cls=meta.loc[gene,'dev_best_class']; score=meta.loc[gene,'gene-score']; dis_cols=['Epilepsy','ID','ACC','Autism','Cerebral_Palsy','NCARS']; nd=int(meta.loc[gene,dis_cols].astype(float).sum()); go=meta.loc[gene,'GO_AXON']; adh=meta.loc[gene,'AxonOrAdhesion']
    fig=plt.figure(figsize=(13.0,8.0)); outer=fig.add_gridspec(2,1,height_ratios=[1.0,1.2],hspace=.42,top=.86,bottom=.075,left=.07,right=.935)
    top=outer[0].subgridspec(1,2,wspace=.28); ax1=fig.add_subplot(top[0]); ax2=fig.add_subplot(top[1])
    # A single-cell region x age (best class)
    sub=g[g['class_projection']==cls].copy(); gene_col=gcol[gene.upper()]
    for ds in DS:
        ss=sub[sub['dataset']==ds].copy(); ss['age_group']=pd.Categorical(ss['age_group'],AGE,ordered=True); ss=ss.sort_values('age_group'); xx=[AGE.index(a) for a in ss['age_group']]; yy=[float(mat.loc[rid,gene_col]) for rid in ss['group_id']]
        ax1.plot(xx,yy,marker='o',ms=2.6,lw=1.25,color=DS_COL[ds],label=DS_LABEL[ds])
    ax1.set_xlim(-.3,6.3); ax1.set_xticks(range(7)); ax1.set_xticklabels([AGE_SHORT[a] for a in AGE],rotation=38,ha='right',fontsize=5.6); ax1.set_title(f'A  Single-cell pseudobulk: region × age\n(best class: {cls})',loc='left',fontsize=8.2,fontweight='bold',pad=3); ax1.set_ylabel('Mean log expr',fontsize=7); ax1.grid(axis='y',color='#ececec',lw=.4); ax1.set_axisbelow(True); ax1.spines[['top','right']].set_visible(False); ax1.legend(frameon=False,loc='upper right',fontsize=6,handlelength=1.1,labelspacing=.3)
    # B Stereo trajectory
    ax2.plot(range(6),M.loc[gene].to_numpy(float),marker='o',ms=2.8,lw=1.35,color='#C03D3D',label='Cortex')
    ax2.plot(range(6),R.loc[gene].to_numpy(float),marker='s',ms=2.2,lw=1.1,ls='--',color='#777777',label='Non-cortex')
    ax2.set_xlim(-.25,5.25); ax2.set_xticks(range(6)); ax2.set_xticklabels(STAGES,rotation=38,ha='right',fontsize=6); ax2.set_title('B  Stereo-seq: cortex vs non-cortex\n(all six stages)',loc='left',fontsize=8.2,fontweight='bold',pad=3); ax2.set_ylabel('Mean log expr',fontsize=7); ax2.grid(axis='y',color='#ececec',lw=.4); ax2.set_axisbelow(True); ax2.spines[['top','right']].set_visible(False); ax2.legend(frameon=False,loc='upper right',fontsize=6,handlelength=1.6,labelspacing=.3)
    # C spatial maps all six stages
    bot=outer[1].subgridspec(1,7,width_ratios=[1,1,1,1,1,1,.035],wspace=.06); sc=None
    for j,st in enumerate(STAGES):
        ax=fig.add_subplot(bot[j]); X,m,co=store[st]; gi=allgenes.index(gene); vals=X[m,gi]; q99=np.quantile(vals,.99); rel=np.clip(vals/max(q99,1e-6),0,1)
        ax.scatter(co[:,0],co[:,1],s=.10,c='#D9D9D9',linewidths=0,rasterized=True,alpha=.65)
        ss=1.05 if st in ('E12.5','E14.5') else (.42 if st in ('E16.5','P1') else .30)
        sc=ax.scatter(co[m,0],co[m,1],s=ss,c=rel,cmap='Reds',vmin=0,vmax=1,linewidths=0,rasterized=True)
        ax.set_aspect('equal'); ax.axis('off'); ax.set_title(f'{st}\n(n={int(m.sum()):,})',fontsize=6.9,fontweight='bold',pad=2)
    cax=fig.add_subplot(bot[6]); cb=fig.colorbar(sc,cax=cax); cb.set_label('Relative expression\n(per-gene 0–99th pct)',fontsize=5.8); cb.ax.tick_params(labelsize=5.2)
    # titles / footer
    fig.suptitle(f'{gene}   |   {cls}   |   SFARI score {int(score) if pd.notna(score) else "NA"}   |   {nd}/6 co-diseases   |   GO_AXON={int(go)}',x=.5,y=.985,fontsize=12,fontweight='bold')
    fig.text(.07,.49,'C  Stereo-seq spatial expression across all six stages (colored = cortical spots; gray = other brain spots)',fontsize=8.2,fontweight='bold',ha='left')
    fig.text(.5,.018,'Cortical spots: E12.5/E14.5 region_14=Cortex; E16.5 Pall+Pall VZ; P1/P14 cortex_area=1; P7 cortical layers L1–L6.  Spatial color is normalized within each gene and stage to the 99th percentile of cortical spots.  Single-cell pseudobulk: local 46-group matrix; Stereo X is already log-normalized.  Descriptive validation, no p-values.',ha='center',fontsize=5.7,color='#555555')
    stem=f'{page_no:02d}_{gene}_integrated'
    fig.savefig(os.path.join(PAGEDIR,stem+'.png'),dpi=600,bbox_inches='tight'); fig.savefig(os.path.join(PAGEDIR,stem+'.pdf'),bbox_inches='tight'); plt.close(fig)
    return stem
# annotation table
ann=meta.loc[allgenes,[c for c in ['gene-score','dev_best_class','dev_address_rank','dev_validated_strong','GO_AXON','AxonOrAdhesion','Epilepsy','ID','ACC','Autism','Cerebral_Palsy','NCARS'] if c in meta.columns]].copy(); ann.insert(0,'gene',allgenes); ann.to_csv(os.path.join(DATADIR,'integrated_25gene_annotations.csv'),index=False)
# copy source tables
for f in ['SFARI_GO_AXON_25genes.csv']:
    p=os.path.join(BASE,'SFARI_intersection',f)
    if os.path.exists(p): shutil.copy2(p,os.path.join(DATADIR,'SFARI_GO_AXON_25_genes.csv'))
for f in ['stereo_all6_cortex_mean.csv','stereo_all6_noncortex_mean.csv','pseudobulk_group_summary_projection.csv']:
    p=os.path.join(SRC,f) if f.startswith('stereo') else os.path.join(BASE,'discovery_inputs',f)
    if os.path.exists(p): shutil.copy2(p,os.path.join(DATADIR,f))
# build all pages
stems=[]
for i,gene in enumerate(allgenes,1):
    stems.append(page(gene,i)); print('page',i,gene,flush=True)
# merge
w=PdfWriter()
for st in stems:
    r=PdfReader(os.path.join(PAGEDIR,st+'.pdf'))
    for pg in r.pages: w.add_page(pg)
combined=os.path.join(OUT,'00_Figure2_integrated_25genes_three_data.pdf')
with open(combined,'wb') as fh: w.write(fh)
print('merged pages',len(PdfReader(combined).pages),combined,flush=True)
print('DONE_INTEGRATED',flush=True)
