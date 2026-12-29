# Publication-quality re-plot of hub, integration, validation and GO figures (Fig11-Fig14).
import os, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery'; DATA=os.path.join(BASE,'data'); RES=os.path.join(BASE,'results'); FIG=os.path.join(BASE,'figures_publication'); os.makedirs(FIG,exist_ok=True)
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; AGEAB=['E10.5–15.5','E16–18.5','P0–2','P3–7','P8–12','P13–28','Adult']; CLS=['CPN_like','SCPN','CThPN']; CLSCOL={'CPN_like':'#B2182B','SCPN':'#E08214','CThPN':'#2166AC'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'axes.linewidth':0.6,'xtick.major.width':0.5,'ytick.major.width':0.5,'xtick.major.size':2.2,'ytick.major.size':2.2,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
def save(fig,name):
    fig.savefig(os.path.join(FIG,name+'.png'),dpi=600,bbox_inches='tight'); fig.savefig(os.path.join(FIG,name+'.pdf'),bbox_inches='tight'); plt.close(fig)
def panel(ax,letter,x=-0.12,y=1.05):
    ax.text(x,y,letter,transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left',clip_on=False)
# ---------- WGCNA hub ----------
inp=pd.read_csv(os.path.join(DATA,'wgcna_input_pseudobulk.csv')).set_index('sample_id'); info=pd.read_csv(os.path.join(DATA,'wgcna_sample_info.csv')).set_index('sample_id').loc[inp.index]; gm=pd.read_csv(os.path.join(RES,'wgcna_pb_gene_modules.csv')); mods=sorted([int(x) for x in gm['module'].unique() if int(x)>0])
mecols=['#2166AC','#1B7837','#B2182B','#E08214']; me_df=pd.DataFrame(index=inp.index); traits=pd.DataFrame({'age_index':info['age_index'].astype(float)},index=inp.index); rows=[]; hub=[]
for k in mods:
    gs=gm.loc[gm['module']==k,'gene'].tolist(); gs=[g for g in gs if g in inp.columns]; Z=inp[gs].to_numpy(float); Z=(Z-Z.mean(0))/(Z.std(0)+1e-12); me=Z.mean(1); me_df[f'M{k}']=me
    r,p=stats.pearsonr(me,traits['age_index'].values); rows.append({'module':f'M{k}','n_genes':len(gs),'r':r,'p':p})
    rr=np.array([np.corrcoef(Z[:,j],me)[0,1] for j in range(Z.shape[1])]); o=np.argsort(-rr)
    for rank,j in enumerate(o,1): hub.append({'module':f'M{k}','gene':gs[j],'kME':float(rr[j]),'rank':rank})
tr=pd.DataFrame(rows).set_index('module'); hub=pd.DataFrame(hub); print(tr,flush=True)
# Fig11a
fig,ax=plt.subplots(figsize=(4.3,2.9)); im=ax.imshow(tr[['r']].values,aspect='auto',cmap='RdBu_r',vmin=-1,vmax=1); ax.set_yticks(range(len(tr))); ax.set_yticklabels([f'{m} (n={int(tr.loc[m,"n_genes"])})' for m in tr.index],fontsize=6.5); ax.set_xticks([0]); ax.set_xticklabels(['Age index (0–6)'])
for i,m in enumerate(tr.index): ax.text(0,i,f'{tr.loc[m,"r"]:+.2f}{"*" if tr.loc[m,"p"]<0.05 else ""}',ha='center',va='center',fontsize=7,color='white' if abs(tr.loc[m,'r'])>.6 else 'black')
cb=fig.colorbar(im,ax=ax,fraction=.06,pad=.05); cb.set_label('Pearson r (n = 43)',fontsize=6.5); cb.ax.tick_params(labelsize=6); ax.set_title('WGCNA modules vs developmental age\n(class & dataset residualized)',fontsize=8,fontweight='bold'); fig.tight_layout(); save(fig,'Fig11a_WGCNA_module_trait_heatmap')
# Fig11b
fig,ax=plt.subplots(figsize=(5.6,3.5)); x=np.arange(len(AGE))
for i,m in enumerate(tr.index):
    vv=[me_df.loc[info['age_group'].astype(str).values==a,m].mean() if (info['age_group'].astype(str).values==a).any() else np.nan for a in AGE]; ax.plot(x,vv,marker='o',ms=3,lw=1.35,color=mecols[i],label=f'{m} (n={int(tr.loc[m,"n_genes"])}; age r={tr.loc[m,"r"]:+.2f})')
ax.axhline(0,color='#bdbdbd',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=40,ha='right',fontsize=6); ax.set_ylabel('Mean module eigengene (z)'); ax.legend(frameon=False,fontsize=5.8,loc='center left',bbox_to_anchor=(1.0,.5)); ax.set_title('WGCNA module trajectories across age',fontsize=8.3,fontweight='bold'); fig.tight_layout(); save(fig,'Fig11b_WGCNA_module_trajectories')
# Fig11c network (M1 top18)
best=max(tr.index,key=lambda m:abs(tr.loc[m,'r'])); k=int(best[1:]); sub=hub[hub['module']==best].sort_values('kME',ascending=False).head(18); gs=sub['gene'].tolist(); Z=inp[gs].to_numpy(float); C=np.corrcoef(Z.T); pos={g:(np.cos(2*np.pi*i/len(gs)),np.sin(2*np.pi*i/len(gs))) for i,g in enumerate(gs)}
fig,ax=plt.subplots(figsize=(6.2,6.0)); th=.55
for i in range(len(gs)):
    for j in range(i+1,len(gs)):
        r=C[i,j]
        if abs(r)>th: ax.plot([pos[gs[i]][0],pos[gs[j]][0]],[pos[gs[i]][1],pos[gs[j]][1]],color='#666666',lw=.35+1.1*(abs(r)-th)/(1-th),alpha=.30)
for i,g in enumerate(gs):
    xx,yy=pos[g]; ax.scatter(xx,yy,s=70+240*sub.iloc[i]['kME'],color='#2166AC',edgecolor='white',linewidth=.7,zorder=3); ax.text(xx*1.17,yy*1.17,g,ha='center',va='center',fontsize=6.2)
ax.set_aspect('equal'); ax.axis('off'); ax.set_ylim(-1.25,1.25); ax.set_title(f'Hub-gene coexpression network: {best}\n(top 18 kME hubs; edges |r| > {th})',fontsize=8,fontweight='bold'); ax.text(0,-1.35,'Node size ∝ kME; edges = |Pearson r| across 43 residualized samples',ha='center',fontsize=5.8,color='#444444'); fig.tight_layout(); save(fig,'Fig11c_WGCNA_hub_network')
# Fig11d hub ranking
top=hub.sort_values('kME',ascending=False).head(25).iloc[::-1]; fig,ax=plt.subplots(figsize=(5.6,5.1)); cols_m={'M1':'#2166AC','M2':'#1B7837','M3':'#B2182B','M4':'#E08214'}; ax.barh(range(len(top)),top['kME'],color=[cols_m.get(m,'#762A83') for m in top['module']]); ax.set_yticks(range(len(top))); ax.set_yticklabels(top['gene'],fontsize=6.2); ax.set_xlabel('kME (within-module connectivity)'); ax.set_xlim(0,1.02); ax.set_title('WGCNA hub genes (top kME per module)',fontsize=8.3,fontweight='bold')
for i,(v,m) in enumerate(zip(top['kME'],top['module'])): ax.text(v+.008,i,m,va='center',fontsize=5.3)
h=[plt.Rectangle((0,0),1,1,color=c) for c in ['#2166AC','#1B7837','#B2182B','#E08214']]; ax.legend(h,['M1','M2','M3','M4'],frameon=False,fontsize=6,loc='lower right'); fig.tight_layout(); save(fig,'Fig11d_WGCNA_hub_ranking')
# ---------- Integration ----------
gated=pd.read_csv(os.path.join(RES,'E_address_gated_candidates.csv')); clean=pd.read_csv(os.path.join(RES,'E_evidence_matrix_all_genes.csv'),low_memory=False); sel=gated.head(30).copy()
cols=['rank_DEG','rank_Age_x_class','rank_Age_timing','rank_Sharegene','rank_Hub_early','address_score']; labels=['A. DEG\nclass','A. Age×class','D. Age\ntiming','B. Sharegene','C. Hub\nearly/mid','Address\ncomposite']; Z0=sel[cols].to_numpy(float); Z=(Z0-Z0.min(0))/(Z0.max(0)-Z0.min(0)+1e-9)
fig,ax=plt.subplots(figsize=(6.6,8.3)); im=ax.imshow(Z,aspect='auto',cmap='YlGnBu',vmin=0,vmax=1); ax.set_yticks(range(len(sel))); ax.set_yticklabels([f'{g}  [{c}]' for g,c in zip(sel['gene'],sel['best_class'].str.replace('_like',''))],fontsize=6.2); ax.set_xticks(range(6)); ax.set_xticklabels(labels,rotation=35,ha='right',fontsize=6.2)
for i in range(len(sel)): ax.text(5.58,i,f'{sel.iloc[i]["address_score"]:.3f}',va='center',ha='left',fontsize=5.8)
ax.set_xlim(-.5,6.7); cb=fig.colorbar(im,ax=ax,fraction=.026,pad=.04); cb.set_label('Relative strength within top 30',fontsize=6.5); cb.ax.tick_params(labelsize=6); ax.set_title('Address-focused integrated evidence: top 30 candidates',fontsize=8.3,fontweight='bold'); fig.tight_layout(); save(fig,'Fig12a_address_evidence_heatmap')
# Fig12b
sel2=gated.head(30).iloc[::-1]; fig,ax=plt.subplots(figsize=(6.0,6.7)); ax.barh(range(len(sel2)),sel2['address_score'],color=[CLSCOL.get(c,'#777777') for c in sel2['best_class']]); ax.set_yticks(range(len(sel2))); ax.set_yticklabels(sel2['gene'],fontsize=6.2); ax.set_xlabel('Address-focused evidence score (rank-based)'); ax.set_xlim(0,1.0); ax.set_title('Top 30 address-focused candidates',fontsize=8.3,fontweight='bold',pad=20)
for i,v in enumerate(sel2['address_score']): ax.text(v+.006,i,f'{v:.3f}',va='center',fontsize=5.4)
h=[plt.Rectangle((0,0),1,1,color=CLSCOL[c]) for c in CLS]; ax.legend(h,CLS,frameon=False,fontsize=6,loc='lower center',bbox_to_anchor=(.5,1.005),ncol=3); fig.tight_layout(); save(fig,'Fig12b_address_ranking')
# Fig12c provisional20 trajectories
meta=pd.read_csv(os.path.join(DATA,'discovery_sample_info.csv')); M=pd.read_csv(os.path.join(DATA,'discovery_matrix_logexpr.csv.gz')); genes=M.columns.to_numpy(); M=M.to_numpy(float); meta['class_projection']=meta['class_projection'].astype(str); meta['age_group']=meta['age_group'].astype(str)
prov=pd.read_csv(os.path.join(RES,'E_provisional20_address_class_balanced.csv')); fig,axs=plt.subplots(4,5,figsize=(9.0,7.6),sharex=True); x=np.arange(len(AGE))
for k,(ax,g,grp) in enumerate(zip(axs.ravel(),prov['gene'],prov['provisional_group'])):
    gi=list(genes).index(g); vals=[]
    for c in CLS:
        vv=[M[(meta['class_projection'].values==c)&(meta['age_group'].values==a),gi].mean() if ((meta['class_projection'].values==c)&(meta['age_group'].values==a)).any() else np.nan for a in AGE]; vals.append(vv)
    allv=np.concatenate(vals); mu=np.nanmean(allv); sd=np.nanstd(allv)+1e-9
    for c,vv in zip(CLS,vals): ax.plot(x,(np.array(vv)-mu)/sd,marker='o',ms=2.5,lw=1.05,color=CLSCOL[c],label=c)
    ax.set_title(f'{g}  [{grp}]',fontsize=6.6,fontweight='bold'); ax.axhline(0,color='#d9d9d9',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=55,ha='right',fontsize=5); ax.tick_params(axis='y',labelsize=5); panel(ax,'ABCDEFGHIJKLMNOPQRST'[k],x=-.17,y=1.04)
h=[plt.Line2D([0],[0],color=CLSCOL[c],marker='o',ms=3,lw=1.05,label=c) for c in CLS]; fig.legend(handles=h,loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,.995),fontsize=6.2); fig.suptitle('Provisional class-balanced 20: developmental trajectories (address-focused ranking)',y=1.03,fontsize=8.5); fig.tight_layout(); save(fig,'Fig12c_provisional20_trajectories')
# Fig12d stream support
bins=[int((clean['n_streams_address']==k).sum()) for k in range(5)]; fig,ax=plt.subplots(figsize=(4.5,3.1)); ax.bar(range(5),bins,color=['#D9D9D9','#C6DBEF','#6BAED6','#3182BD','#08519C']); ax.set_xticks(range(5)); ax.set_xlabel('Number of streams in top 10%'); ax.set_ylabel('Number of genes'); ax.set_title('Independent support for address-focused genes',fontsize=8,fontweight='bold');
for i,v in enumerate(bins): ax.text(i,v+max(bins)*.012,str(v),ha='center',fontsize=6.3)
fig.tight_layout(); save(fig,'Fig12d_stream_support')
# ---------- Validation ----------
val=pd.read_csv(os.path.join(RES,'F_validation_summary.csv')); pv=pd.read_csv(os.path.join(RES,'F_provisional20_validation.csv')); pset=set(pv['gene'])
x=val['discovery_beta'].astype(float); y=val['VIS_2025_effect'].astype(float); ok=np.isfinite(x)&np.isfinite(y); xx=x[ok].values; yy=y[ok].values; cc=val.loc[ok,'best_class']; pts=val.loc[ok,'gene'].isin(pset)
fig,(ax,axl)=plt.subplots(1,2,figsize=(9.4,4.9),gridspec_kw={'width_ratios':[2.35,1]}); ax.axhline(0,color='#bdbdbd',lw=.6); ax.axvline(0,color='#bdbdbd',lw=.6)
for c in CLS:
    m=(cc==c).values & (~pts).values; ax.scatter(xx[m],yy[m],s=11,c=CLSCOL[c],alpha=.55,linewidths=0,label=c)
m=pts.values; ax.scatter(xx[m],yy[m],s=26,facecolors='white',edgecolors='black',linewidth=.8,zorder=4,label='Provisional 20')
# numbered provisional points; side key avoids overplotting labels
for i,row in pv.iterrows(): ax.annotate(str(i+1),(row['discovery_beta'],row['VIS_2025_effect']),fontsize=5.0,ha='center',va='center',zorder=6,bbox=dict(boxstyle='circle,pad=0.10',fc='white',ec='none',alpha=.85),clip_on=False)
b,a=np.polyfit(xx,yy,1); xr=np.linspace(xx.min(),xx.max(),50); ax.plot(xr,a+b*xr,color='#333333',lw=.8,ls='--'); r=np.corrcoef(xx,yy)[0,1]; ax.set_xlabel('Discovery class effect (log-normalized)'); ax.set_ylabel('VIS donor-level paired class effect'); ax.set_title(f'Discovery vs VIS donor-level validation (r = {r:.2f})',fontsize=8.3,fontweight='bold'); ax.legend(frameon=False,fontsize=5.8,loc='upper left'); panel(ax,'A',x=-.10,y=1.05)
axl.axis('off'); axl.set_xlim(0,1); axl.set_ylim(0,1); axl.text(0,1.015,'Provisional 20',fontsize=7.3,fontweight='bold',va='bottom'); 
for i,g in enumerate(pv['gene']):
    col=0 if i<10 else 1; row=i%10; axl.text(.02+col*.50,.925-row*.094,f'{i+1:02d}  {g}',fontsize=6.1,color=CLSCOL[pv['best_class'].iloc[i]],fontweight='bold')
fig.tight_layout(); save(fig,'Fig13a_discovery_vs_VIS_donor')
# Fig13b
sel=gated.head(30)[['gene','best_class']].merge(val[['gene','discovery_beta','VIS_2025_effect','S1_2021_effect','PFC_lab_v2_effect']],on='gene',how='left'); cols=['discovery_beta','VIS_2025_effect','S1_2021_effect','PFC_lab_v2_effect']; labels=['Discovery','VIS donor','SSp sample','PFC sample']; Z=sel[cols].to_numpy(float); vmax=np.nanmax(np.abs(Z)); fig,ax=plt.subplots(figsize=(6.8,8.2)); im=ax.imshow(Z,aspect='auto',cmap='RdBu_r',vmin=-vmax,vmax=vmax); ax.set_yticks(range(len(sel))); ax.set_yticklabels([f'{g} [{c}]' for g,c in zip(sel['gene'],sel['best_class'].str.replace('_like',''))],fontsize=6.0); ax.set_xticks(range(4)); ax.set_xticklabels(labels,rotation=35,ha='right',fontsize=6.2)
for i in range(len(sel)):
    for j in range(4): ax.text(j,i,f'{Z[i,j]:+.2f}',ha='center',va='center',fontsize=5.6,color='white' if abs(Z[i,j])>.62*vmax else 'black')
ax.set_title('Discovery vs sample/donor-level class effects (top 30)',fontsize=8.3,fontweight='bold'); cb=fig.colorbar(im,ax=ax,fraction=.03,pad=.03); cb.set_label('Class effect (log-normalized)',fontsize=6.5); cb.ax.tick_params(labelsize=6); fig.tight_layout(); save(fig,'Fig13b_validation_effect_heatmap')
# Fig13c
counts=[('VIS FDR < 0.1',int(val['vis_fdr_lt_0.1'].sum()),'#9ECAE1'),('VIS FDR < 0.05',int(val['vis_fdr_lt_0.05'].sum()),'#6BAED6'),('Sign match, 3 datasets',int(val['replicated_all3_sign'].sum()),'#55A868'),('Validated strong',int(val['validated_strong'].sum()),'#2171B5'),('Validated medium',int(val['validated_medium'].sum()),'#C44E52')]
fig,ax=plt.subplots(figsize=(6.2,2.8)); ax.barh([x[0] for x in counts],[x[1] for x in counts],color=[x[2] for x in counts]); ax.set_xlabel('Number of gated candidates (n = 279)'); ax.set_xlim(0,300); ax.set_title('Sample/donor-level validation summary',fontsize=8.3,fontweight='bold')
for i,(nm,v,col) in enumerate(counts): ax.text(v+2,i,str(v),va='center',fontsize=6.4)
fig.tight_layout(); save(fig,'Fig13c_validation_summary')
# ---------- GO ----------
go=pd.read_csv(os.path.join(RES,'G_enrichr_strong.csv')); go=go[(go['gene_set']=='GO_Biological_Process_2023')].sort_values('adjp').drop_duplicates('term').head(18).iloc[::-1]; v=-np.log10(np.maximum(go['adjp'],1e-300)); fig,ax=plt.subplots(figsize=(7.2,5.1)); ax.barh(range(len(go)),v,color='#2E8B57'); ax.set_yticks(range(len(go))); ax.set_yticklabels([t[:78] for t in go['term']],fontsize=6); ax.set_xlabel('−log$_{10}$ adjusted P (Enrichr)'); ax.set_title('GO Biological Process enrichment: validated candidates (n = 267)',fontsize=8.3,fontweight='bold');
for i,xv in enumerate(v): ax.text(xv+.06,i,f'{xv:.1f}',va='center',fontsize=5.7)
fig.tight_layout(); save(fig,'Fig14_GO_enrichment_validated_candidates')
print('DONE_CHIJ',flush=True)
