# Build donor/sample-level pseudobulk for gated candidate genes (VIS + S1 + PFC) for validation.
import os, time, gc, h5py, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23'; OUT=os.path.join(BASE,'08_address_discovery'); DATA=os.path.join(OUT,'data'); RES=os.path.join(OUT,'results')
CAND=pd.read_csv(os.path.join(RES,'E_address_gated_candidates.csv')); cand=CAND['gene'].tolist(); print('candidates',len(cand),flush=True)
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']
def age_group(a):
    a=str(a)
    if a in ['E10.5','E11.5','E12.5','E13.5','E14.5','E15.5']: return 'E10.5-E15.5'
    if a in ['E16','E16.5','E17','E17.5','E18','E18.5']: return 'E16-E18.5'
    if a in ['P0','P1','P2']: return 'P0-P2'
    if a in ['P3','P4','P5','P6','P7']: return 'P3-P7'
    if a in ['P8','P9','P10','P11','P12']: return 'P8-P12'
    if a.startswith('P') and a!='P56' and 13<=int(a[1:])<=28: return 'P13-P28'
    if a in ['P56','Adult']: return 'Adult'
    return 'Other'
def proj(c):
    c=str(c)
    if c.startswith('CPN'): return 'CPN_like'
    if c=='SCPN': return 'SCPN'
    if c=='CThPN': return 'CThPN'
    return 'Other'
# ---------- S1/PFC sample-level ----------
print('read joint',flush=True); a=ad.read_h5ad(os.path.join(BASE,'05_S1_PFC_joint','data','S1_PFC_joint_common.h5ad')); jo=a.obs.copy(); Xj=a.X.tocsr(); gj=np.asarray(a.var_names.astype(str)); 
jo['class_projection']=[proj(x) for x in jo['class_coarse']]; jo['age_group']=[age_group(x) for x in jo['age_raw']]; jo['dataset']=jo['dataset'].astype(str); jo['sample']=jo['sample'].astype(str)
keep=jo['class_projection'].isin(['CPN_like','SCPN','CThPN']).to_numpy(); jo=jo.loc[keep].reset_index(drop=True); Xj=Xj[keep]
gidx=np.array([list(gj).index(g) for g in cand]); print('S1/PFC filtered',Xj.shape,flush=True)
keyj=(jo['dataset']+'|'+jo['sample']+'|'+jo['class_projection']).to_numpy(); codes,u=pd.factorize(keyj,sort=False); n=len(jo); ng=len(u); G=sp.csr_matrix((np.ones(n,dtype=np.float32),(codes,np.arange(n))),shape=(ng,n)); cnt=np.asarray(G.sum(axis=1)).ravel().astype(int); sub=Xj[:,gidx]; sums=(G@sub).toarray().astype(np.float64); bin=sub.copy(); bin.data[:]=1; det=(G@bin).toarray().astype(np.float32); jmeans=(sums/cnt[:,None]).astype(np.float32); jdet=(det/cnt[:,None]).astype(np.float32)
jmeta=[]
for k,key in enumerate(u):
    ds,sam,cl=key.split('|'); ix=np.where(codes==k)[0]; jmeta.append({'dataset':ds,'sample':sam,'age_group':jo['age_group'].iloc[ix[0]],'class_projection':cl,'n_cells':int(cnt[k])})
jmeta=pd.DataFrame(jmeta); del a,Xj,jo; gc.collect(); print('S1/PFC groups',jmeta.shape,flush=True)
# ---------- VIS sample-level streaming ----------
print('stream VIS',flush=True); VX='/home/fanxiaoyu/DevVIS_scRNA/DevVIS_scRNA_processed.h5ad'; h=h5py.File(VX,'r'); g=h['X']; shape=tuple(int(x) for x in g.attrs['shape']); indptr=g['indptr'][:].astype(np.int64); vg=[x.decode() for x in h['var']['_index'][:]]; vidx=np.array([vg.index(gname) for gname in cand]); print('VIS',shape,flush=True)
meta=pd.read_csv(os.path.join(BASE,'07_three_cortex','results','VIS_metadata_full_568654.csv'),usecols=['class_projection','age_group','donor_name'],low_memory=False); meta=meta.reset_index(drop=True); print('VIS meta',meta.shape,flush=True)
vok=meta['class_projection'].isin(['CPN_like','SCPN','CThPN']).to_numpy(); valid_meta=meta.loc[vok].reset_index(drop=True); keysv=(meta['donor_name'].astype(str)+'|'+meta['class_projection'].astype(str)).to_numpy(); vuniq,vcodes=np.unique(keysv[vok],return_inverse=True); gids_v=np.full(len(meta),-1,dtype=np.int64); gids_v[vok]=vcodes; ngv=len(vuniq); print('VIS groups',ngv,'ok cells',int(vok.sum()),flush=True)
sums_v=np.zeros((ngv,len(cand)),dtype=np.float64); det_v=np.zeros((ngv,len(cand)),dtype=np.float32); cnt_v=np.zeros(ngv,dtype=np.int64)
chunk=10000; t0=time.time()
for i0 in range(0,shape[0],chunk):
    i1=min(i0+chunk,shape[0]); nr=i1-i0; p0=int(indptr[i0]); p1=int(indptr[i1]); d=g['data'][p0:p1]; ix=g['indices'][p0:p1]; ip=np.asarray(indptr[i0:i1+1],dtype=np.int64)-p0; sub=sp.csr_matrix((d.astype(np.float32),ix.astype(np.int32),ip),shape=(nr,shape[1])); rs=np.asarray(sub.sum(axis=1)).ravel().astype(np.float64); sub.data*=(1e4/rs)[np.repeat(np.arange(nr),np.diff(sub.indptr))].astype(np.float32); np.log1p(sub.data,out=sub.data); subc=sub[:,vidx]; gs=gids_v[i0:i1]; uq=np.unique(gs[gs>=0])
    for gid in uq:
        rows=np.where(gs==gid)[0]; s=subc[rows]; sums_v[gid]+=np.asarray(s.sum(axis=0)).ravel(); bin=s.copy(); bin.data[:]=1; det_v[gid]+=np.asarray(bin.sum(axis=0)).ravel(); cnt_v[gid]+=len(rows)
    if (i0//chunk)%10==0: print('VIS chunk',i0,'/',shape[0],'sec',round(time.time()-t0,1),flush=True)
del g,h; gc.collect(); print('VIS loaded',flush=True)
vk=np.where(cnt_v>0)[0]; vmeta=[]
for k in vk:
    ds,cl=vuniq[k].split('|'); ix=np.where(vcodes==k)[0]; vmeta.append({'dataset':'VIS_2025','sample':str(valid_meta['donor_name'].iloc[ix[0]]),'age_group':str(valid_meta['age_group'].iloc[ix[0]]),'class_projection':cl,'n_cells':int(cnt_v[k])})
vmeta=pd.DataFrame(vmeta); vmeans=(sums_v[vk]/cnt_v[vk,None]).astype(np.float32); vdet=(det_v[vk]/cnt_v[vk,None]).astype(np.float32); print('VIS groups kept',vmeta.shape,flush=True)
# combine
X=np.vstack([jmeans,vmeans]); D=np.vstack([jdet,vdet]); obs=pd.concat([jmeta,vmeta],ignore_index=True); obs['group_id']=obs['dataset']+'|'+obs['sample']+'|'+obs['class_projection']; 
ann=ad.AnnData(X=X,obs=obs,var=pd.DataFrame(index=pd.Index(cand,name=None))); ann.layers['detection_fraction']=D; ann.uns['note']='sample/donor-level pseudobulk of gated candidate genes; S1/PFC log-normalized mean; VIS log1p CP10K mean; donor_name for VIS; sample for S1/PFC'; ann.write_h5ad(os.path.join(DATA,'sample_level_candidates.h5ad')); obs.to_csv(os.path.join(DATA,'sample_level_candidate_groups.csv'),index=False); print('SAVED',ann.shape,obs['dataset'].value_counts().to_dict(),flush=True); print('DONE',flush=True)
