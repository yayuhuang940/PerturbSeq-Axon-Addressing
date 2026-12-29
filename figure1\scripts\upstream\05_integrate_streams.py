# Integrate four independent developmental discovery streams; two rankings:
#  - address-focused: class DEG + age-class divergence + sharegene + early/mid network hub
#  - overall: also includes general age timing and all hubs (dominated by late mature programs; kept for transparency)
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import rankdata
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery'; DATA=os.path.join(BASE,'data'); RES=os.path.join(BASE,'results'); FIG=os.path.join(BASE,'figures')
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; AGEAB=['E10.5-15.5','E16-18.5','P0-2','P3-7','P8-12','P13-28','Adult']; CLS=['CPN_like','SCPN','CThPN']; CLSCOL={'CPN_like':'#C44E52','SCPN':'#DD8452','CThPN':'#4C72B0'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':110,'savefig.dpi':250})
meta=pd.read_csv(os.path.join(DATA,'discovery_sample_info.csv')); df=pd.read_csv(os.path.join(DATA,'discovery_matrix_logexpr.csv.gz')); genes=df.columns.to_numpy(); M=df.to_numpy(float); del df
deg=pd.read_csv(os.path.join(RES,'A_deg_class_age_stats.csv')); sh=pd.read_csv(os.path.join(RES,'B_sharegene_gene_summary.csv')); tm=pd.read_csv(os.path.join(RES,'D_temporal_gene_modules.csv')); hub=pd.read_csv(os.path.join(RES,'C_wgcna_hubgenes.csv')); mt=pd.read_csv(os.path.join(RES,'C_wgcna_module_traits.csv')); gm=pd.read_csv(os.path.join(RES,'C_wgcna_gene_modules.csv'))
ev=deg.copy().merge(sh,on='gene',how='left').merge(tm[['gene','temporal_module']],on='gene',how='left'); ev['hub_max_kME']=ev['gene'].map(hub.groupby('gene')['kME'].max()); ev['hub_module']=ev['gene'].map(hub.sort_values('kME',ascending=False).drop_duplicates('gene').set_index('gene')['module']); age_r=mt[mt['trait']=='age_index'].set_index('module')['r'].to_dict(); ev['hub_module_age_r']=ev['hub_module'].map(age_r)
for c in CLS: ev[f'n_same_{c}']=ev[f'n_ds_same_sign_{c}'].fillna(0)
best=ev['best_class']; ev['best_class_n_same']=[ev.loc[i,f'n_same_{c}'] for i,c in best.items()]; ev['best_class_fdr']=[ev.loc[i,f'fdr_{c}'] for i,c in best.items()]; ev['best_class_p']=[ev.loc[i,f'p_{c}'] for i,c in best.items()]; ev['deg_effect']=ev['max_abs_beta']*(ev['best_class_n_same']/3.0)
int_fdr=ev[[f'int_fdr_{c}' for c in CLS]].min(axis=1); ev['int_min_fdr']=int_fdr; ev['interaction_evidence']=ev['max_abs_int']*np.minimum(-np.log10(np.maximum(int_fdr,1e-300)),20)/10; ev['age_evidence']=ev['age_partial_R2']*np.minimum(-np.log10(np.maximum(ev['age_fdr'],1e-300)),20)/10; ev['share_evidence']=ev['share_n_ds_max'].fillna(0)*2+ev['share_n_classes_core'].fillna(0)
bad=ev['gene'].str.match(r'^(Rps|Rpl|mt-|Gm\d|Xist|Tsix|Ddx3y|Eif2s3y|Uty|Kdm5d)')|ev['gene'].isin(['Actb','Gapdh','Malat1']); ev['excluded_blacklist']=bad
def rp(x):
    x=np.asarray(x,float); x=np.nan_to_num(x,nan=0.0); return (rankdata(x,method='average')-1)/(len(x)-1)
ev['rank_DEG']=rp(ev['deg_effect']); ev['rank_Age_x_class']=rp(ev['interaction_evidence']); ev['rank_Age_timing']=rp(ev['age_evidence']); ev['rank_Sharegene']=rp(ev['share_evidence']); ev['rank_Hub_kME']=rp(ev['hub_max_kME'].fillna(0)); ev['hub_early']=np.where(ev['hub_module'].isin(['M2','M3','M4']),ev['hub_max_kME'].fillna(0),0.0); ev['rank_Hub_early']=rp(ev['hub_early'])
ev['composite_score']=0.30*ev['rank_DEG']+0.20*ev['rank_Age_x_class']+0.15*ev['rank_Age_timing']+0.15*ev['rank_Sharegene']+0.20*ev['rank_Hub_kME']
ev['address_score']=0.35*ev['rank_DEG']+0.25*ev['rank_Age_x_class']+0.20*ev['rank_Sharegene']+0.20*ev['rank_Hub_early']
ev['n_streams_top10pct']=sum((ev[c]>=0.90).astype(int) for c in ['rank_DEG','rank_Age_x_class','rank_Sharegene','rank_Hub_kME','rank_Age_timing'])
ev['n_streams_address']=sum((ev[c]>=0.90).astype(int) for c in ['rank_DEG','rank_Age_x_class','rank_Sharegene','rank_Hub_early'])
clean=ev[~ev['excluded_blacklist']].copy(); clean['final_rank']=clean['composite_score'].rank(ascending=False,method='min').astype(int); clean['address_rank']=clean['address_score'].rank(ascending=False,method='min').astype(int); clean=clean.sort_values('address_rank')
clean.to_csv(os.path.join(RES,'E_evidence_matrix_all_genes.csv'),index=False)
# gated address shortlist: require class FDR<0.1, cross-dataset direction consistent in >=2 datasets, sharegene in >=2 datasets
gate=(clean['best_class_fdr']<0.1)&(clean['best_class_n_same']>=2)&(clean['share_n_ds_max']>=2); gated=clean[gate].copy().sort_values('address_score',ascending=False); gated['address_gated_rank']=gated['address_score'].rank(ascending=False,method='min').astype(int); gated.to_csv(os.path.join(RES,'E_address_gated_candidates.csv'),index=False)
gated.head(100).to_csv(os.path.join(RES,'E_top100_address_candidates.csv'),index=False)
clean.sort_values('composite_score',ascending=False).head(100).to_csv(os.path.join(RES,'E_top100_overall_candidates.csv'),index=False)
clean.sort_values('composite_score',ascending=False).head(200).to_csv(os.path.join(RES,'E_top200_overall_candidates.csv'),index=False)
# provisional 20 = class-balanced from gated address ranking (for review only; not a frozen final 20)
prov=[]
for c,n in [('CPN_like',8),('CThPN',6),('SCPN',6)]:
    x=gated[gated['best_class']==c].drop_duplicates('gene').head(n).copy(); x['provisional_group']=c; prov.append(x)
prov=pd.concat(prov,ignore_index=True); prov.to_csv(os.path.join(RES,'E_provisional20_address_class_balanced.csv'),index=False); prov.to_csv(os.path.join(RES,'E_provisional20_class_balanced.csv'),index=False)
clean.sort_values('composite_score',ascending=False).head(20).to_csv(os.path.join(RES,'E_provisional20_overall.csv'),index=False)
print('PROVISIONAL ADDRESS 20\n',prov[['gene','provisional_group','address_gated_rank','address_score','max_abs_beta','best_class_fdr','max_abs_int','int_min_fdr','share_n_ds_max','hub_module','hub_max_kME','temporal_module']].to_string(index=False),flush=True)
print('\nTOP ADDRESS 35\n',gated[['address_gated_rank','gene','best_class','address_score','max_abs_beta','best_class_fdr','max_abs_int','int_min_fdr','share_n_ds_max','hub_module','hub_max_kME','temporal_module']].head(35).to_string(index=False),flush=True)
# ---------- Fig E1 evidence heatmap: top 30 gated address ----------
sel=gated.head(30).copy(); cols=['rank_DEG','rank_Age_x_class','rank_Age_timing','rank_Sharegene','rank_Hub_early','address_score']; labels=['A. DEG\nclass','A. Age×class\ndivergence','D. Age\ntiming','B. Sharegene','C. Hub\nearly/mid','Address\ncomposite']; Zraw=sel[cols].to_numpy(float); Z=(Zraw-Zraw.min(axis=0))/(Zraw.max(axis=0)-Zraw.min(axis=0)+1e-9)
fig,ax=plt.subplots(figsize=(7.8,10.5)); im=ax.imshow(Z,aspect='auto',cmap='YlGnBu',vmin=0,vmax=1)
ax.set_yticks(range(len(sel))); ax.set_yticklabels(sel['gene'],fontsize=8); ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels,rotation=35,ha='right')
for i in range(len(sel)):
    ax.text(5.58,i,f'{sel.iloc[i]["address_score"]:.3f}',va='center',ha='left',fontsize=6.5); ax.text(-0.7,i,sel.iloc[i]['best_class'][:5],va='center',ha='right',fontsize=6,color=CLSCOL.get(sel.iloc[i]['best_class'],'k'))
ax.set_xlim(-2.0,6.5); cb=fig.colorbar(im,ax=ax,fraction=.03,pad=.02); cb.set_label('relative strength within displayed top 30'); ax.set_title('E. Address-focused integrated evidence: top 30 data-driven candidates'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig12a_address_evidence_heatmap.png'),bbox_inches='tight'); plt.close(fig)
# ---------- Fig E2 ranking bar: top 30 gated address ----------
sel2=gated.head(30).iloc[::-1]; fig,ax=plt.subplots(figsize=(8,8)); colors=[CLSCOL.get(c,'#888') for c in sel2['best_class']]; ax.barh(range(len(sel2)),sel2['address_score'],color=colors); ax.set_yticks(range(len(sel2))); ax.set_yticklabels(sel2['gene'],fontsize=7); ax.set_xlabel('address-focused evidence score (rank-based)'); ax.set_title('E. Top 30 address-focused candidates'); 
for i,v in enumerate(sel2['address_score']): ax.text(v+.002,i,f'{v:.3f}',va='center',fontsize=6)
ax.set_xlim(0,1.0); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig12b_address_ranking.png'),bbox_inches='tight'); plt.close(fig)
# ---------- Fig E3 provisional 20 trajectories ----------
fig,axs=plt.subplots(4,5,figsize=(14,10),sharex=True); x=np.arange(len(AGE))
for ax,g,grp in zip(axs.ravel(),prov['gene'],prov['provisional_group']):
    gi=list(genes).index(g); vals=[]; allv=[]
    for c in CLS:
        vv=[M[(meta['class_projection'].to_numpy()==c)&(meta['age_group'].to_numpy()==a),gi].mean() if ((meta['class_projection'].to_numpy()==c)&(meta['age_group'].to_numpy()==a)).any() else np.nan for a in AGE]; vals.append(vv); allv+=list(vv)
    allv=np.array(allv); mu=np.nanmean(allv); sd=np.nanstd(allv)+1e-9
    for c,vv in zip(CLS,vals): ax.plot(x,(np.array(vv)-mu)/sd,marker='o',ms=3,lw=1.2,color=CLSCOL[c],label=c)
    ax.set_title(f'{g}  [{grp}]',fontsize=8); ax.axhline(0,color='#ddd',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=55,ha='right',fontsize=6)
axs[0,0].legend(fontsize=6,frameon=False); fig.suptitle('E. Provisional class-balanced 20 (address-focused ranking): developmental trajectories',y=1.01); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig12c_provisional20_trajectories.png'),bbox_inches='tight'); plt.close(fig)
# ---------- Fig E4 stream support ----------
bins=[int((clean['n_streams_address']==k).sum()) for k in range(5)]; fig,ax=plt.subplots(figsize=(6,4)); ax.bar(range(5),bins,color=['#d9d9d9','#c6dbef','#9ecae1','#6baed6','#3182bd']); ax.set_xticks(range(5)); ax.set_xlabel('number of streams in top 10% (address score)'); ax.set_ylabel('genes'); ax.set_title('E. Independent support for address-focused genes');
for i,v in enumerate(bins): ax.text(i,v,str(v),ha='center',va='bottom',fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig12d_stream_support.png'),bbox_inches='tight'); plt.close(fig)
print('DONE',flush=True)
