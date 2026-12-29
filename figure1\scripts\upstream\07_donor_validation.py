# Sample/donor-level paired class validation of gated candidates.
import os, numpy as np, pandas as pd, anndata as ad
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery'; DATA=os.path.join(BASE,'data'); RES=os.path.join(BASE,'results'); FIG=os.path.join(BASE,'figures'); DS=['VIS_2025','S1_2021','PFC_lab_v2']; DSAB={'VIS_2025':'VIS donor','S1_2021':'SSp sample','PFC_lab_v2':'PFC sample'}; CLS=['CPN_like','SCPN','CThPN']; CLSCOL={'CPN_like':'#C44E52','SCPN':'#DD8452','CThPN':'#4C72B0'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':110,'savefig.dpi':250})
a=ad.read_h5ad(os.path.join(DATA,'sample_level_candidates.h5ad')); X=np.asarray(a.X,float); genes=np.asarray(a.var_names.astype(str)); obs=a.obs.copy(); obs['sample']=obs['sample'].astype(str); obs['class_projection']=obs['class_projection'].astype(str); obs['dataset']=obs['dataset'].astype(str)
gated=pd.read_csv(os.path.join(RES,'E_address_gated_candidates.csv')); gmap=gated.set_index('gene'); # discovery signed beta for each class
print('loaded',X.shape,obs.shape,flush=True)
def bh(p):
    p=np.asarray(p,float); q=np.full_like(p,np.nan); ok=np.isfinite(p); m=ok.sum()
    if m==0: return q
    pv=p[ok]; o=np.argsort(pv); z=np.empty(m); z[o]=pv[o]*m/np.arange(1,m+1); z[o]=np.minimum.accumulate(z[o][::-1])[::-1]; q[ok]=np.clip(z,0,1); return q
rows=[]
for ds in DS:
    ixds=np.where(obs['dataset'].values==ds)[0]; o=obs.iloc[ixds].copy(); Xd=X[ixds]
    for c in CLS:
        # per sample: class c mean and mean of available other classes; require group n>=20
        samples=sorted(o['sample'].unique()); diffs=[]; pairids=[]
        for sam in samples:
            ic=np.where((o['sample'].values==sam)&(o['class_projection'].values==c)&(o['n_cells'].values>=20))[0]
            io=np.where((o['sample'].values==sam)&(o['class_projection'].values!=c)&(o['class_projection'].isin(CLS))&(o['n_cells'].values>=20))[0]
            if len(ic)!=1 or len(io)<1: continue
            other=Xd[io].mean(0); diffs.append(Xd[ic[0]]-other); pairids.append(sam)
        if len(diffs)>=3:
            D=np.vstack(diffs); n=len(D); eff=D.mean(0); sd=D.std(0,ddof=1); se=sd/np.sqrt(n); t=eff/(se+1e-12); pv=2*stats.t.sf(np.abs(t),n-1); pv[np.isnan(pv)]=1.0; t[se==0]=0; pv[se==0]=1.0
        else:
            n=len(diffs); eff=np.full(len(genes),np.nan); t=np.full(len(genes),np.nan); pv=np.full(len(genes),np.nan)
        fdr=bh(pv); disc=np.array([gmap.loc[g,f'beta_{c}'] if g in gmap.index else np.nan for g in genes]); signmatch=(np.sign(eff)==np.sign(disc)) if n>=3 else np.full(len(genes),False)
        for i,g in enumerate(genes): rows.append({'gene':g,'class':c,'dataset':ds,'n_pairs':n,'effect':float(eff[i]),'t':float(t[i]),'p':float(pv[i]),'fdr':float(fdr[i]),'discovery_beta':float(disc[i]),'sign_match':bool(signmatch[i])})
        print(ds,c,'n_pairs',n,'valid',int(np.isfinite(pv).sum()),flush=True)
long=pd.DataFrame(rows); long.to_csv(os.path.join(RES,'F_validation_paired_long.csv'),index=False)
# best class summary
summ=[]
for _,r in gated.iterrows():
    g=r['gene']; c=r['best_class']; out={'gene':g,'best_class':c,'address_gated_rank':r['address_gated_rank'],'address_score':r['address_score'],'discovery_beta':r[f'beta_{c}'],'discovery_fdr':r[f'fdr_{c}'],'discovery_n_same':r[f'n_ds_same_sign_{c}'],'share_n_ds_max':r['share_n_ds_max'],'hub_module':r['hub_module'],'hub_max_kME':r.get('hub_max_kME'),'temporal_module':r.get('temporal_module')}
    for ds in DS:
        x=long[(long['gene']==g)&(long['class']==c)&(long['dataset']==ds)]
        if len(x)==0: continue
        x=x.iloc[0]; out[f'{ds}_effect']=x['effect']; out[f'{ds}_p']=x['p']; out[f'{ds}_fdr']=x['fdr']; out[f'{ds}_n']=x['n_pairs']; out[f'{ds}_sign_match']=x['sign_match']
    sign_cols=[f'{ds}_sign_match' for ds in DS]; out['n_ds_sign_match']=int(sum(bool(out.get(k,False)) for k in sign_cols)); out['vis_fdr_lt_0.1']=bool(out.get('VIS_2025_fdr',1)<0.1); out['vis_fdr_lt_0.05']=bool(out.get('VIS_2025_fdr',1)<0.05); out['vis_sign_match']=bool(out.get('VIS_2025_sign_match',False)); out['ssp_sign_match']=bool(out.get('S1_2021_sign_match',False)); out['pfc_sign_match']=bool(out.get('PFC_lab_v2_sign_match',False))
    out['replicated_all3_sign']=out['vis_sign_match'] and out['ssp_sign_match'] and out['pfc_sign_match']; out['validated_strong']=out['vis_fdr_lt_0.1'] and out['vis_sign_match'] and out['ssp_sign_match'] and out['pfc_sign_match']; out['validated_medium']=out['vis_sign_match'] and (out['vis_fdr_lt_0.1'] or out['ssp_sign_match'] or out['pfc_sign_match'])
    summ.append(out)
summ=pd.DataFrame(summ); summ=summ.sort_values(['validated_strong','validated_medium','n_ds_sign_match','address_gated_rank'],ascending=[False,False,False,True]); summ.to_csv(os.path.join(RES,'F_validation_summary.csv'),index=False)
summ[summ['validated_strong']].to_csv(os.path.join(RES,'F_validated_strong_candidates.csv'),index=False); summ[summ['validated_medium']].to_csv(os.path.join(RES,'F_validated_medium_candidates.csv'),index=False)
print('validation counts: strong',int(summ['validated_strong'].sum()),'medium',int(summ['validated_medium'].sum()),'all3sign',int(summ['replicated_all3_sign'].sum()),'VIS_FDR<0.1',int(summ['vis_fdr_lt_0.1'].sum()),'VIS_FDR<0.05',int(summ['vis_fdr_lt_0.05'].sum()),flush=True)
print('TOP validated\n',summ[summ['validated_strong']][['gene','best_class','address_gated_rank','discovery_beta','discovery_fdr','VIS_2025_effect','VIS_2025_fdr','S1_2021_effect','S1_2021_fdr','PFC_lab_v2_effect','share_n_ds_max','hub_module']].head(30).to_string(index=False),flush=True)
# ---------- Fig F1 discovery vs VIS donor effect ----------
fig,ax=plt.subplots(figsize=(7.8,6.6)); x=summ['discovery_beta'].astype(float); y=summ['VIS_2025_effect'].astype(float); ok=np.isfinite(x)&np.isfinite(y); x=x[ok]; y=y[ok]; cc=summ.loc[ok,'best_class']; strong=summ.loc[ok,'validated_strong']; med=summ.loc[ok,'validated_medium']; ax.axhline(0,color='#bbb',lw=.6); ax.axvline(0,color='#bbb',lw=.6)
for c in CLS:
    m=(cc==c).values; ax.scatter(x[m],y[m],s=18 if c!=CLS[0] else 22,c=CLSCOL[c],alpha=.65,edgecolor='none',label=c)
for i in np.where(strong.values)[0]: ax.annotate(summ.loc[ok].iloc[i]['gene'],(x.iloc[i],y.iloc[i]),fontsize=6,xytext=(3,2),textcoords='offset points')
ax.set_xlabel('discovery class effect (pseudobulk group-level, log-normalized)'); ax.set_ylabel('VIS donor-level paired class effect'); r=np.corrcoef(x,y)[0,1]; nmax=int(pd.to_numeric(summ['VIS_2025_n'],errors='coerce').max()) if 'VIS_2025_n' in summ else 0; ax.set_title(f'F. Discovery vs donor-level validation\nVIS paired donor effect (up to {nmax} donor pairs); r={r:.2f}'); ax.legend(frameon=False,fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig13a_discovery_vs_VIS_donor.png'),bbox_inches='tight'); plt.close(fig)
# ---------- Fig F2 effect heatmap top30 gated ----------
sel=summ.sort_values('address_gated_rank').head(30).copy(); cols=['discovery_beta','VIS_2025_effect','S1_2021_effect','PFC_lab_v2_effect']; labels=['Discovery','VIS donor','SSp sample','PFC sample']; Z=sel[cols].to_numpy(float); vmax=np.nanmax(np.abs(Z)); fig,ax=plt.subplots(figsize=(7.6,10)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-vmax,vmax=vmax); ax.set_yticks(range(len(sel))); ax.set_yticklabels(sel['gene'],fontsize=8); ax.set_xticks(range(4)); ax.set_xticklabels(labels,rotation=35,ha='right')
for i in range(len(sel)):
    for j,c in enumerate(cols):
        v=Z[i,j]; ax.text(j,i,f'{v:+.2f}',ha='center',va='center',fontsize=6,color='white' if abs(v)>.65*vmax else 'black')
ax.set_title('F. Discovery vs sample/donor-level class effects (top 30 gated candidates)'); cb=fig.colorbar(im,ax=ax,fraction=.03,pad=.02); cb.set_label('class effect (log-normalized)'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig13b_validation_effect_heatmap.png'),bbox_inches='tight'); plt.close(fig)
# ---------- Fig F3 validation summary bars ----------
counts={'VIS FDR<0.1':int(summ['vis_fdr_lt_0.1'].sum()),'VIS FDR<0.05':int(summ['vis_fdr_lt_0.05'].sum()),'all 3 sign match':int(summ['replicated_all3_sign'].sum()),'strong (VIS FDR<0.1 + 3 sign)':int(summ['validated_strong'].sum()),'medium (VIS sign + any support)':int(summ['validated_medium'].sum())}
fig,ax=plt.subplots(figsize=(7.8,4.2)); ax.barh(list(counts.keys()),list(counts.values()),color=['#9ecae1','#6baed6','#55a868','#2e7d32','#c44e52']); ax.set_xlabel('gated candidates (n=279)'); ax.set_title('F. Sample/donor-level validation of gated candidates');
for i,v in enumerate(counts.values()): ax.text(v+.5,i,str(v),va='center',fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig13c_validation_summary.png'),bbox_inches='tight'); plt.close(fig)
# ---------- Fig F4 provisional 20 validation status ----------
prov=pd.read_csv(os.path.join(RES,'E_provisional20_address_class_balanced.csv')); pv=prov.merge(summ,on='gene',how='left',suffixes=('','_val')); pv.to_csv(os.path.join(RES,'F_provisional20_validation.csv'),index=False)
print('PROVISIONAL20 validation\n',pv[['gene','best_class','discovery_beta','discovery_fdr','VIS_2025_effect','VIS_2025_fdr','S1_2021_effect','S1_2021_fdr','PFC_lab_v2_effect','n_ds_sign_match','validated_strong']].to_string(index=False),flush=True)
print('DONE',flush=True)
