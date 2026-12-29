# Extract 25-gene expression for ALL six processed developmental Stereo-seq stages.
# NOTE: X in these processed h5ad objects is already log-normalized (verified range 0.27-7.8; layers hold raw counts). Use X directly; do NOT renormalize.
import os, sys, time, gc
sys.path.insert(0, r'E:\User\文档\deepseek-harness\default-workspace\_work\pydeps')
import h5py, numpy as np
BASE=r'E:\User\文档\deepseek-harness\default-workspace\perturb_review_work'; SD=r'F:\2.实验结果\1.Perturb Gene Screening\Development Mouse Brain stereo-seq\h5ad Data\processed'; OUT=os.path.join(BASE,'Figure2_validation_local'); os.makedirs(OUT,exist_ok=True)
STAGES=['E12.5','E14.5','E16.5','P1','P7','P14']
genes='NFIB LHX2 AUTS2 TBR1 CDH2 RFX3 EPHB1 ANK3 CUX2 UNC5D RELN DCC RPH3A CDH13 CDH11 BCL11B PLXNA4 KIRREL3 CNTNAP2 NR2F1 ADCY1 FEZF2 NEO1 NTRK3 PRICKLE1'.split()
def getcol(f,c):
    if c not in f['obs']: return None
    g=f['obs'][c]
    if isinstance(g,h5py.Group):
        if 'categories' in g:
            cats=[x.decode() if isinstance(x,bytes) else str(x) for x in g['categories'][:]]; codes=g['codes'][:]; return np.array([cats[i] if i>=0 else 'NA' for i in codes])
        return g[list(g.keys())[0]][:]
    return g[:]
def extract(stage):
    t0=time.time(); fn=os.path.join(SD,stage+'_processed.h5ad'); h=h5py.File(fn,'r'); X=h['X']; n,ng=tuple(int(x) for x in X.attrs['shape']); indptr=np.asarray(X['indptr'][:],dtype=np.int64); indices=np.asarray(X['indices'][:],dtype=np.int32); data=np.asarray(X['data'][:],dtype=np.float32)
    vk='gene_short_name' if 'gene_short_name' in h['var'] else '_index'; vg=np.array([x.decode() if isinstance(x,bytes) else str(x) for x in h['var'][vk][:]]); vgu={g.upper():i for i,g in enumerate(vg)}; gidx=np.array([vgu[g] for g in genes],dtype=np.int32); mapcol=np.full(ng,-1,dtype=np.int16); mapcol[gidx]=np.arange(len(genes),dtype=np.int16)
    mask=np.isin(indices,gidx); pos=np.where(mask)[0]; rows=np.searchsorted(indptr,pos,side='right')-1; cols=mapcol[indices[pos]]; sub=np.zeros((n,len(genes)),dtype=np.float32); sub[rows,cols]=data[pos]
    coords=np.asarray(h['obsm']['spatial'][:],dtype=np.float32)
    colsout={}
    for key,src in [('annotation','annotation'),('annotation3','annotation3'),('region','region'),('region14','region_14'),('cortex_area','cortex_area')]:
        v=getcol(h,src); colsout[key]=v.astype(str) if v is not None else np.array(['NA']*n)
    out=os.path.join(OUT,'stereo_'+stage+'_25genes.npz'); np.savez_compressed(out,X=sub,coords=coords,genes=np.array(genes),**colsout); print(stage,'n',n,'nnz',len(data),'log X range',float(sub.min()),float(sub.max()),'sec',round(time.time()-t0,1),flush=True)
    h.close(); del X,indptr,indices,data,mask,pos,rows,cols,sub,coords; gc.collect()
if __name__=='__main__':
    for st in STAGES: extract(st)
    print('DONE_ALL_STEREO_EXTRACT',flush=True)
