# Discovery streams A (class DEG / age-class interaction), B (Sharegene), D (temporal modules)
import os, warnings, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
from sklearn.cluster import KMeans
warnings.filterwarnings('ignore')
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery'; DATA=os.path.join(BASE,'data'); RES=os.path.join(BASE,'results'); FIG=os.path.join(BASE,'figures'); os.makedirs(RES,exist_ok=True); os.makedirs(FIG,exist_ok=True)
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; AGEAB=['E10.5-15.5','E16-18.5','P0-2','P3-7','P8-12','P13-28','Adult']; CLS=['CPN_like','SCPN','CThPN']; DS=['S1_2021','PFC_lab_v2','VIS_2025']; DSAB={'S1_2021':'SSp','PFC_lab_v2':'PFC','VIS_2025':'VIS'}
CLSCOL={'CPN_like':'#C44E52','SCPN':'#DD8452','CThPN':'#4C72B0'}; DSCOL={'S1_2021':'#DD8452','PFC_lab_v2':'#4C72B0','VIS_2025':'#55A868'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':110,'savefig.dpi':250})
def bh(p):
    p=np.asarray(p,float); q=np.full_like(p,np.nan); ok=np.isfinite(p)&~np.isnan(p); m=ok.sum()
    if m==0: return q
    pv=p[ok]; o=np.argsort(pv); z=np.empty(m); z[o]=pv[o]*m/np.arange(1,m+1); z[o]=np.minimum.accumulate(z[o][::-1])[::-1]; q[ok]=np.clip(z,0,1); return q
def ols(M,D,coef=1):
    n,p=D.shape; B=np.linalg.lstsq(D,M,rcond=None)[0]; E=M-D@B; df=n-p; s2=(E**2).sum(0)/df; inv=np.linalg.pinv(D.T@D); se=np.sqrt(np.maximum(s2*inv[coef,coef],1e-30)); t=B[coef]/se; pv=2*stats.t.sf(np.abs(t),df); return B[coef],pv
def dm(cols):  # dummy matrix without intercept
    return np.asarray(pd.get_dummies(pd.Categorical(cols),drop_first=True),float)
meta=pd.read_csv(os.path.join(DATA,'discovery_sample_info.csv')); _mdf=pd.read_csv(os.path.join(DATA,'discovery_matrix_logexpr.csv.gz')); genes=np.array(_mdf.columns,dtype=str); M=_mdf.to_numpy(float); del _mdf
print('loaded',M.shape,'meta',meta.shape,flush=True)
# Design pieces
age=meta['age_index'].to_numpy(float); dsd=dm(meta['dataset']); n=len(meta)
# ---------- A. class effects: one-vs-rest, adjusted for age + dataset ----------
deg=pd.DataFrame({'gene':genes})
for c in CLS:
    isc=(meta['class_projection'].to_numpy()==c).astype(float); D=np.column_stack([np.ones(n),isc,age,dsd]); b,p=ols(M,D,1); deg[f'beta_{c}']=b; deg[f'fdr_{c}']=bh(p); deg[f'p_{c}']=p
    # per-dataset betas (sign consistency)
    bs=[]
    for d in DS:
        ix=(meta['dataset'].to_numpy()==d); Md=M[ix]; isd=isc[ix]; ad=age[ix]; Dd=np.column_stack([np.ones(ix.sum()),isd,ad]); bd,_=ols(Md,Dd,1); bs.append(bd)
    deg[f'dsbeta_{c}_SSp'],deg[f'dsbeta_{c}_PFC'],deg[f'dsbeta_{c}_VIS']=bs
    deg[f'n_ds_same_sign_{c}']=(np.sign(np.vstack(bs))==np.sign(b)[None,:]).sum(axis=0)
# age effect (additive)
D_age=np.column_stack([np.ones(n),age,dm(meta['class_projection']),dm(meta['dataset'])]); age_b,age_p=ols(M,D_age,1); deg['age_beta']=age_b; deg['age_fdr']=bh(age_p); deg['age_p']=age_p
# partial R2 of age
D0=np.column_stack([np.ones(n),dm(meta['class_projection']),dm(meta['dataset'])]); B0=np.linalg.lstsq(D0,M,rcond=None)[0]; sse0=((M-D0@B0)**2).sum(0); B1=np.linalg.lstsq(D_age,M,rcond=None)[0]; sse1=((M-D_age@B1)**2).sum(0); deg['age_partial_R2']=np.clip((sse0-sse1)/np.maximum(sse0,1e-12),0,1)
# age x class interaction, one-vs-rest
for c in CLS:
    isc=(meta['class_projection'].to_numpy()==c).astype(float); D=np.column_stack([np.ones(n),isc,age,isc*age,dsd]); b,p=ols(M,D,3); deg[f'int_beta_{c}']=b; deg[f'int_fdr_{c}']=bh(p); deg[f'int_p_{c}']=p
deg['max_abs_beta']=deg[[f'beta_{c}' for c in CLS]].abs().max(axis=1); deg['max_abs_int']=deg[[f'int_beta_{c}' for c in CLS]].abs().max(axis=1); deg['best_class']=deg[[f'beta_{c}' for c in CLS]].idxmax(axis=1).str.replace('beta_','',regex=False)
deg.to_csv(os.path.join(RES,'A_deg_class_age_stats.csv'),index=False)
# top DEG tables
for c in CLS:
    x=deg.sort_values([f'fdr_{c}',f'beta_{c}'],ascending=[True,False]).head(300); x[['gene',f'beta_{c}',f'fdr_{c}',f'n_ds_same_sign_{c}',f'dsbeta_{c}_SSp',f'dsbeta_{c}_PFC',f'dsbeta_{c}_VIS']].to_csv(os.path.join(RES,f'A_top_class_{c}.csv'),index=False)
# ---------- B. Sharegene: top200 positive class genes per dataset/class, cross-dataset & cross-class ----------
share_rows=[]; sets={}
for c in CLS:
    for d in DS:
        ix=(meta['dataset'].to_numpy()==d); Md=M[ix]; isc=(meta['class_projection'].to_numpy()[ix]==c).astype(float); ad=age[ix]; Dd=np.column_stack([np.ones(ix.sum()),isc,ad]); b,p=ols(Md,Dd,1); order=np.argsort(-b); sel=[g for g,bb in zip(genes[order],b[order]) if bb>0][:200]; sets[(c,d)]=set(sel)
        for rank,g in enumerate(sel,1): share_rows.append({'class':c,'dataset':d,'gene':g,'rank':rank,'beta':float(b[list(genes).index(g)])})
pd.DataFrame(share_rows).to_csv(os.path.join(RES,'B_sharegene_top200_sets.csv'),index=False)
# per gene/class membership pattern
sg=[]
for c in CLS:
    for g in genes:
        mem=tuple(1 if g in sets[(c,d)] else 0 for d in DS)
        if any(mem): sg.append({'class':c,'gene':g,'mem_SSp':mem[0],'mem_PFC':mem[1],'mem_VIS':mem[2],'n_ds':sum(mem),'pattern':''.join(map(str,mem))})
sg=pd.DataFrame(sg); sg.to_csv(os.path.join(RES,'B_sharegene_membership.csv'),index=False)
# per-gene share summary
sh=pd.DataFrame({'gene':genes}); sh['share_n_ds_max']=0; sh['share_n_classes_core']=0; sh['share_best_class']=''; sh['share_patterns']=''
for g in genes:
    x=sg[sg['gene']==g]
    if len(x)==0: continue
    sh.loc[sh['gene']==g,'share_n_ds_max']=int(x['n_ds'].max()); sh.loc[sh['gene']==g,'share_best_class']=x.sort_values('n_ds',ascending=False)['class'].iloc[0]
    core=x[x['n_ds']>=2]; sh.loc[sh['gene']==g,'share_n_classes_core']=int(core['class'].nunique()); sh.loc[sh['gene']==g,'share_patterns']=';'.join(f'{r["class"]}:{r["pattern"]}' for _,r in x[x['n_ds']>=2].iterrows())
sh.to_csv(os.path.join(RES,'B_sharegene_gene_summary.csv'),index=False)
# core sets: class core = in top200 in >=2 datasets
core={c:set(sh[(sh['share_best_class']==c)&(sh['share_n_ds_max']>=2)]['gene']) for c in CLS}
# class-shared core: any gene core in >=2 classes
class_share=sh[sh['share_n_classes_core']>=2].sort_values(['share_n_classes_core','share_n_ds_max'],ascending=False); class_share.to_csv(os.path.join(RES,'B_sharegene_cross_class_core.csv'),index=False)
# ---------- D. temporal modules ----------
# residualize class + dataset, build age profiles
D_cd=np.column_stack([np.ones(n),dm(meta['class_projection']),dm(meta['dataset'])]); Bcd=np.linalg.lstsq(D_cd,M,rcond=None)[0]; R=M-D_cd@Bcd
# gene x age mean residual profile
prof=np.vstack([R[age==i].mean(0) for i in range(len(AGE))]).T  # genes x 7
pz=(prof-prof.mean(1,keepdims=True))/(prof.std(1,keepdims=True)+1e-9)
v=pz.var(1); top_idx=np.argsort(-v)[:3000]; km=KMeans(n_clusters=5,n_init=20,random_state=42).fit(pz[top_idx]); rawlab=km.labels_; order=np.argsort([pz[top_idx][rawlab==k].mean(0).argmax() for k in range(5)]); remap={old:new for new,old in enumerate(order)}; lab=np.array([remap[x] for x in rawlab]); modname=['T1_early','T2_early-mid','T3_mid','T4_mid-late','T5_late']
tmod=pd.DataFrame({'gene':genes[top_idx],'temporal_cluster':lab}); tmod['temporal_module']=[modname[x] for x in lab]
# add age/partialR2 info
tmod=tmod.merge(deg[['gene','age_beta','age_fdr','age_partial_R2']],on='gene',how='left')
# module mean profiles & timing
mod_profiles={}; mod_timing={}
for k in range(5):
    ix=top_idx[lab==k]; mp=pz[ix].mean(0); mod_profiles[modname[k]]=mp; mod_timing[modname[k]]=float(np.sum(mp*np.arange(len(AGE)))/np.sum(np.clip(mp,0,None)) if np.sum(np.clip(mp,0,None))>0 else np.nan)
pd.DataFrame(mod_profiles,index=AGE).to_csv(os.path.join(RES,'D_temporal_module_profiles.csv'))
tmod.to_csv(os.path.join(RES,'D_temporal_gene_modules.csv'),index=False)
# top genes per module by correlation with module profile
top_genes_mod={}
for k in range(5):
    ix=top_idx[lab==k]; mp=pz[ix].mean(0); rr=np.array([np.corrcoef(pz[i],mp)[0,1] for i in ix]); o=np.argsort(-rr)[:25]; top_genes_mod[modname[k]]=list(genes[ix[o]])
pd.DataFrame([{'module':m,'top25_genes':';'.join(v)} for m,v in top_genes_mod.items()]).to_csv(os.path.join(RES,'D_temporal_module_top_genes.csv'),index=False)
# ---------- FIGURES ----------
# Fig A1 volcano
fig,axs=plt.subplots(1,3,figsize=(15,4.8))
for ax,c in zip(axs,CLS):
    x=deg[f'beta_{c}'].values; y=-np.log10(np.maximum(deg[f'fdr_{c}'].values,1e-300)); up=deg[f'beta_{c}'].values>0; sig=deg[f'fdr_{c}'].values<0.05
    ax.scatter(x[~sig],y[~sig],s=4,c='#c9c9c9',alpha=.55,rasterized=True); ax.scatter(x[sig&up],y[sig&up],s=6,c=CLSCOL[c],alpha=.7,rasterized=True); ax.scatter(x[sig&~up],y[sig&~up],s=6,c='#6a8caf',alpha=.55,rasterized=True)
    ax.axhline(-np.log10(0.05),color='k',ls='--',lw=.6); ax.axvline(0,color='k',lw=.5)
    # label top 9: combine significance and effect, exclude ribo/mt/sex for labels
    lab=deg.copy(); lab['sc']=(-np.log10(np.maximum(lab[f'fdr_{c}'],1e-300)))*np.sign(lab[f'beta_{c}'])*np.abs(lab[f'beta_{c}'])**0.5
    bad=lab['gene'].str.match(r'^(Rps|Rpl|mt-|Gm\d|Xist|Tsix|Ddx3y|Eif2s3y|Uty|Kdm5d)')|lab['gene'].isin(['Actb','Gapdh','Malat1'])
    l=lab[~bad].sort_values('sc',ascending=False).head(9)
    for _,r in l.iterrows(): ax.annotate(r['gene'],(r[f'beta_{c}'],-np.log10(max(r[f'fdr_{c}'],1e-300))),fontsize=6,xytext=(2,2),textcoords='offset points')
    ax.set_title(f'{c} vs other projection classes'); ax.set_xlabel('class effect (log-normalized)'); ax.set_ylabel('-log10 FDR (pseudobulk-level)')
fig.suptitle('A. Projection-class differential programs (adjusted for age and dataset)',y=1.02); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig08a_DEG_volcano_class.png'),bbox_inches='tight'); plt.close(fig)
# Fig A2 class program heatmap (top 10 per class by beta/fdr; include only positive; exclude blacklist)
program={}
for c in CLS:
    x=deg[deg[f'beta_{c}']>0].sort_values([f'fdr_{c}',f'beta_{c}'],ascending=[True,False]); bad=x['gene'].str.match(r'^(Rps|Rpl|mt-|Gm\d|Xist|Tsix|Ddx3y|Eif2s3y|Uty|Kdm5d)')|x['gene'].isin(['Actb','Gapdh','Malat1']); x=x[~bad]; program[c]=x['gene'].head(10).tolist()
genes_p=sum([program[c] for c in CLS],[]); gidx=[list(genes).index(g) for g in genes_p]; Z=M[:,gidx].T; Z=(Z-Z.mean(1,keepdims=True))/(Z.std(1,keepdims=True)+1e-9)
fig,ax=plt.subplots(figsize=(14,7)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2); ax.set_yticks(range(len(genes_p))); ax.set_yticklabels(genes_p,fontsize=7); ax.set_xticks(range(n)); ax.set_xticklabels([DSAB[d]+' '+AGEAB[AGE.index(a)] for d,a in zip(meta['dataset'],meta['age_group'])],rotation=90,fontsize=6)
for j,(c,gs) in enumerate(program.items()):
    ax.axhline(len(genes_p)-1 if False else sum(len(program[cc]) for cc in CLS[:j])-0.5,color='k',lw=.5)
ax.set_title('A. Top 10 class-enriched genes per projection class (pseudobulk z-score)'); cb=fig.colorbar(im,ax=ax,fraction=.02); cb.set_label('row z-score'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig08b_DEG_class_program_heatmap.png'),bbox_inches='tight'); plt.close(fig)
# Fig A3 age x class interaction: top 12 by max abs int; class means across age
min_int_fdr=deg[[f'int_fdr_{c}' for c in CLS]].min(axis=1).values
int_top=deg.assign(score=deg['max_abs_int'].values*np.maximum(-np.log10(np.maximum(min_int_fdr,1e-300)),1)).sort_values('score',ascending=False)
bad=int_top['gene'].str.match(r'^(Rps|Rpl|mt-|Gm\d|Xist|Tsix|Ddx3y|Eif2s3y|Uty|Kdm5d)'); int_top=int_top[~bad].head(12)
fig,axs=plt.subplots(3,4,figsize=(14,9),sharex=True); 
for ax,g in zip(axs.ravel(),int_top['gene']):
    gi=list(genes).index(g); vals=[]
    for c in CLS:
        vv=[]; 
        for a in AGE:
            ix=(meta['class_projection'].to_numpy()==c)&(meta['age_group'].to_numpy()==a); vv.append(M[ix,gi].mean() if ix.any() else np.nan)
        vals.append(vv)
    allv=np.concatenate(vals); mu=np.nanmean(allv); sd=np.nanstd(allv)+1e-9
    for c,vv in zip(CLS,vals): ax.plot(range(len(AGE)),(np.array(vv)-mu)/sd,marker='o',ms=3,lw=1.2,color=CLSCOL[c],label=c)
    ax.set_title(g,fontsize=9); ax.axhline(0,color='#ddd',lw=.5); ax.set_xticks(range(len(AGE))); ax.set_xticklabels(AGEAB,rotation=55,ha='right',fontsize=6); ax.tick_params(axis='y',labelsize=6)
axs[0,0].legend(fontsize=6,frameon=False); fig.suptitle('A. Age × class interaction: genes whose developmental trajectory differs by projection class',y=1.01); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig08c_age_class_interaction.png'),bbox_inches='tight'); plt.close(fig)
# Fig B1 sharegene pattern bars
patterns=['100','010','001','110','101','011','111']; plab=['SSp only','PFC only','VIS only','SSp+PFC','SSp+VIS','PFC+VIS','all 3']
fig,axs=plt.subplots(1,3,figsize=(14,4.5),sharey=True)
for ax,c in zip(axs,CLS):
    x=sg[sg['class']==c]; counts=[int((x['pattern']==p).sum()) for p in patterns]; cols=['#bfbfbf']*3+['#9ecae1','#9ecae1','#9ecae1','#3182bd']; ax.bar(range(7),counts,color=cols); ax.set_xticks(range(7)); ax.set_xticklabels(plab,rotation=35,ha='right',fontsize=7); ax.set_title(f'{c}: top200 class genes per dataset'); 
    for i,v in enumerate(counts): ax.text(i,v+max(counts)*.01,str(v),ha='center',fontsize=7)
    ax.set_ylabel('genes' if c==CLS[0] else '')
fig.suptitle('B. Sharegene: overlap of class-enriched genes across SSp / PFC / VIS',y=1.02); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig09a_sharegene_overlap.png'),bbox_inches='tight'); plt.close(fig)
# Fig B2 core heatmap top 15 per class from core (>=2 datasets)
core_genes=[]
for c in CLS:
    x=sg[(sg['class']==c)&(sg['n_ds']>=2)].sort_values('n_ds',ascending=False).drop_duplicates('gene').head(15); core_genes+=x['gene'].tolist()
lead=[]
for c in CLS:
    x=sg[(sg['class']==c)&(sg['n_ds']>=2)].sort_values('n_ds',ascending=False).drop_duplicates('gene').head(15); lead+=['']*0
if core_genes:
    gidx=[list(genes).index(g) for g in core_genes]; Z=M[:,gidx].T; Z=(Z-Z.mean(1,keepdims=True))/(Z.std(1,keepdims=True)+1e-9)
    fig,ax=plt.subplots(figsize=(14,7)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2); ax.set_yticks(range(len(core_genes))); ax.set_yticklabels(core_genes,fontsize=7); ax.set_xticks(range(n)); ax.set_xticklabels([DSAB[d]+' '+AGEAB[AGE.index(a)] for d,a in zip(meta['dataset'],meta['age_group'])],rotation=90,fontsize=6); ax.set_title('B. Cross-dataset shared class-enriched genes (top 15 per class; ≥2 datasets)'); cb=fig.colorbar(im,ax=ax,fraction=.02); cb.set_label('row z-score'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig09b_sharegene_core_heatmap.png'),bbox_inches='tight'); plt.close(fig)
# Fig B3 class sharing bars
counts=[int((sh['share_n_classes_core']==k).sum()) for k in [0,1,2,3]]
fig,ax=plt.subplots(figsize=(5.5,4)); ax.bar(['not core','1 class','2 classes','3 classes'],counts,color=['#d9d9d9','#9ecae1','#3182bd','#08519c']); 
for i,v in enumerate(counts): ax.text(i,v,str(v),ha='center',va='bottom',fontsize=8)
ax.set_ylabel('genes'); ax.set_title('B. Cross-class sharing of core (≥2 datasets) genes'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig09c_sharegene_class_sharing.png'),bbox_inches='tight'); plt.close(fig)
# Fig D1 module heatmap top 15 per module
rows=[]; rowmod=[]
for m in modname:
    gs=top_genes_mod[m][:15]; rows+=gs; rowmod+=[m]*len(gs)
gidx=[list(genes).index(g) for g in rows]; Z=prof[gidx]; Z=(Z-Z.mean(1,keepdims=True))/(Z.std(1,keepdims=True)+1e-9)
fig,ax=plt.subplots(figsize=(7.2,11)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2); ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows,fontsize=6); ax.set_xticks(range(len(AGE))); ax.set_xticklabels(AGEAB,rotation=40,ha='right',fontsize=7)
# module blocks and labels
start=0
for m in modname:
    k=15; ax.axhline(start-.5,color='k',lw=.6); ax.text(len(AGE)-0.5,start+k/2-0.5,m,ha='left',va='center',fontsize=7,color='k'); start+=k
ax.set_title('D. Temporal modules: top age-shape genes (residualized for class & dataset)'); cb=fig.colorbar(im,ax=ax,fraction=.03,pad=.12); cb.set_label('row z-score'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig10a_temporal_module_heatmap.png'),bbox_inches='tight'); plt.close(fig)
# Fig D2 curves
fig,ax=plt.subplots(figsize=(7.5,4.5)); x=np.arange(len(AGE)); cols=['#4c72b0','#55a868','#c44e52','#dd8452','#8172b3']
for m,col in zip(modname,cols):
    v=mod_profiles[m]; ax.plot(x,v,marker='o',lw=1.7,color=col,label=f'{m} (n={int((tmod["temporal_module"]==m).sum())})'); ax.fill_between(x,v,0,color=col,alpha=.08)
ax.axhline(0,color='#bbb',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=35,ha='right'); ax.set_ylabel('mean residual z-score'); ax.legend(fontsize=7,frameon=False); ax.set_title('D. Temporal module trajectories (class- & dataset-adjusted)'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig10b_temporal_module_curves.png'),bbox_inches='tight'); plt.close(fig)
# Fig D3 class program scores across age
fig,ax=plt.subplots(figsize=(7.5,4.5))
for c in CLS:
    gs=program[c]; gi=[list(genes).index(g) for g in gs]; Z=M[:,gi]; Z=(Z-Z.mean(0))/(Z.std(0)+1e-9); score=Z.mean(1)
    vv=[score[(meta['class_projection'].to_numpy()==c)&(meta['age_group'].to_numpy()==a)].mean() if ((meta['class_projection'].to_numpy()==c)&(meta['age_group'].to_numpy()==a)).any() else np.nan for a in AGE]
    ax.plot(x,vv,marker='o',lw=1.8,color=CLSCOL[c],label=c)
ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=35,ha='right'); ax.set_ylabel('mean class-program score'); ax.axhline(0,color='#ddd',lw=.5); ax.legend(frameon=False); ax.set_title('D. Projection-class program divergence across age'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig10c_class_program_divergence.png'),bbox_inches='tight'); plt.close(fig)
# Fig D4 top age genes trajectories
age_top=deg[~deg['gene'].str.match(r'^(Rps|Rpl|mt-|Gm\d|Xist|Tsix|Ddx3y|Eif2s3y|Uty|Kdm5d)')].sort_values('age_partial_R2',ascending=False).head(9)
fig,axs=plt.subplots(3,3,figsize=(11,8),sharex=True)
for ax,g in zip(axs.ravel(),age_top['gene']):
    gi=list(genes).index(g); vals=[]
    for c in CLS:
        vv=[M[(meta['class_projection'].to_numpy()==c)&(meta['age_group'].to_numpy()==a),gi].mean() if ((meta['class_projection'].to_numpy()==c)&(meta['age_group'].to_numpy()==a)).any() else np.nan for a in AGE]; vals.append(vv)
    allv=np.concatenate(vals); mu=np.nanmean(allv); sd=np.nanstd(allv)+1e-9
    for c,vv in zip(CLS,vals): ax.plot(x,(np.array(vv)-mu)/sd,marker='o',ms=3,lw=1.2,color=CLSCOL[c],label=c)
    ax.set_title(g,fontsize=9); ax.axhline(0,color='#ddd',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=55,ha='right',fontsize=6)
axs[0,0].legend(fontsize=6,frameon=False); fig.suptitle('D. Top age-associated genes (partial R²): class trajectories',y=1.01); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig10d_top_age_genes.png'),bbox_inches='tight'); plt.close(fig)
print('DONE',flush=True)
