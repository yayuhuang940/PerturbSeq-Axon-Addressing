# Prepare discovery matrix from 07 three-cortex pseudobulk (projection classes only).
import os, numpy as np, pandas as pd, anndata as ad
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23'; OUT=os.path.join(BASE,'08_address_discovery'); RES=os.path.join(OUT,'results'); DATA=os.path.join(OUT,'data'); os.makedirs(RES,exist_ok=True); os.makedirs(DATA,exist_ok=True)
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; AGE_NUM={'E10.5-E15.5':-6,'E16-E18.5':-2,'P0-P2':1,'P3-P7':5,'P8-P12':10,'P13-P28':20,'Adult':56}
CLS=['CPN_like','SCPN','CThPN']; DS=['S1_2021','PFC_lab_v2','VIS_2025']
a=ad.read_h5ad(os.path.join(BASE,'07_three_cortex','data','pseudobulk_logexpr_three_cortex_projection.h5ad')); M=np.asarray(a.X,dtype=float); obs=a.obs.copy(); genes=np.asarray(a.var_names.astype(str))
keep=obs['class_projection'].isin(CLS).values & (obs['n_cells'].values>=100)
obs=obs.loc[keep].reset_index(drop=True); M=M[keep]
obs['age_index']=obs['age_group'].map({a:i for i,a in enumerate(AGE)}); obs['age_num']=obs['age_group'].map(AGE_NUM); obs['sample_id']=obs['dataset'].astype(str)+'|'+obs['age_group'].astype(str)+'|'+obs['class_projection'].astype(str)
order=obs.sort_values(['dataset','class_projection','age_index']).index.to_numpy(); obs=obs.loc[order].reset_index(drop=True); M=M[order]
print('selected groups',obs.shape,'counts',obs['class_projection'].value_counts().to_dict(),flush=True); print(obs.groupby('dataset')['class_projection'].value_counts().to_dict(),flush=True)
obs.to_csv(os.path.join(DATA,'discovery_sample_info.csv'),index=False)
pd.DataFrame(M,columns=genes).to_csv(os.path.join(DATA,'discovery_matrix_logexpr.csv.gz'),index=False,compression='gzip')
# residualize class + dataset main effects for WGCNA (age-shape modules)
cls=pd.Categorical(obs['class_projection'],categories=CLS); ds=pd.Categorical(obs['dataset'],categories=DS)
D=np.column_stack([np.ones(len(obs)),np.asarray(pd.get_dummies(cls,drop_first=True),dtype=float),np.asarray(pd.get_dummies(ds,drop_first=True),dtype=float)])
beta=np.linalg.lstsq(D,M,rcond=None)[0]; R=M-D@beta
sd=R.std(0); good=sd>0; R=R[:,good]; genes_r=genes[good]; sd=sd[good]; top=np.argsort(-sd)[:8000]; top=np.sort(top); R=R[:,top]; genes_w=genes_r[top]
print('wgcna matrix',R.shape,flush=True)
w=pd.DataFrame(R,columns=genes_w); w.insert(0,'sample_id',obs['sample_id'].values); w.to_csv(os.path.join(DATA,'wgcna_input_pseudobulk.csv'),index=False)
obs[['sample_id','dataset','age_group','class_projection','n_cells','age_index','age_num']].to_csv(os.path.join(DATA,'wgcna_sample_info.csv'),index=False)
print('DONE',flush=True)
