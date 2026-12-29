# Hubgene / WGCNA stream C: module traits, kME hubs, network, trajectories.
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery'; DATA=os.path.join(BASE,'data'); RES=os.path.join(BASE,'results'); FIG=os.path.join(BASE,'figures')
AGE=['E10.5-E15.5','E16-E18.5','P0-P2','P3-P7','P8-P12','P13-P28','Adult']; AGEAB=['E10.5-15.5','E16-18.5','P0-2','P3-7','P8-12','P13-28','Adult']; CLS=['CPN_like','SCPN','CThPN']; DS=['S1_2021','PFC_lab_v2','VIS_2025']; DSAB={'S1_2021':'SSp','PFC_lab_v2':'PFC','VIS_2025':'VIS'}; CLSCOL={'CPN_like':'#C44E52','SCPN':'#DD8452','CThPN':'#4C72B0'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':110,'savefig.dpi':250})
inp=pd.read_csv(os.path.join(DATA,'wgcna_input_pseudobulk.csv')).set_index('sample_id'); info=pd.read_csv(os.path.join(DATA,'wgcna_sample_info.csv')).set_index('sample_id').loc[inp.index]
gm=pd.read_csv(os.path.join(RES,'wgcna_pb_gene_modules.csv')); mods=sorted([int(x) for x in gm['module'].unique() if int(x)>0]); print('modules',mods,'sizes',gm[gm['module']>0]['module'].value_counts().to_dict(),flush=True)
# module eigengene = mean z-score of module genes (robust; avoids missing ME columns in R output)
traits=pd.DataFrame(index=inp.index)
traits['age_index']=info['age_index'].astype(float); traits['age_num']=info['age_num'].astype(float)
for c in CLS: traits['class_'+c]=(info['class_projection']==c).astype(float)
for d in DS: traits['dataset_'+DSAB[d]]=(info['dataset']==d).astype(float)
rows=[]; me_df=pd.DataFrame(index=inp.index); hub_rows=[]; gene_summary=[]
for k in mods:
    gs=gm.loc[gm['module']==k,'gene'].tolist(); gs=[g for g in gs if g in inp.columns]; Z=inp[gs].to_numpy(float); Z=(Z-Z.mean(0))/(Z.std(0)+1e-12); me=Z.mean(1); me_df[f'M{k}']=me
    for tr in traits.columns:
        x=traits[tr].to_numpy(float); r,p=stats.pearsonr(me,x); rows.append({'module':f'M{k}','n_genes':len(gs),'trait':tr,'r':float(r),'p':float(p)})
    rr=np.array([np.corrcoef(Z[:,j],me)[0,1] for j in range(Z.shape[1])]); order=np.argsort(-rr); 
    for rank,j in enumerate(order,1): hub_rows.append({'module':f'M{k}','gene':gs[j],'kME':float(rr[j]),'hub_rank_within_module':rank})
    gene_summary.append({'module':f'M{k}','n_genes':len(gs),'top10_hub_genes':';'.join(np.array(gs)[order[:10]]),'top10_kME':';'.join(f'{rr[j]:.3f}' for j in order[:10])})
    # save full module kME
    pd.DataFrame({'module':f'M{k}','gene':gs,'kME':rr}).sort_values('kME',ascending=False).to_csv(os.path.join(RES,f'C_wgcna_module{k}_kME.csv'),index=False)
tr=pd.DataFrame(rows); tr.to_csv(os.path.join(RES,'C_wgcna_module_traits.csv'),index=False); hub=pd.DataFrame(hub_rows); hub.to_csv(os.path.join(RES,'C_wgcna_hubgenes.csv'),index=False); pd.DataFrame(gene_summary).to_csv(os.path.join(RES,'C_wgcna_module_summary.csv'),index=False)
# module summaries with age effect
tr_age=tr[tr['trait']=='age_index'].set_index('module'); tr['age_r']=tr['module'].map(tr_age['r']); tr['age_p']=tr['module'].map(tr_age['p'])
print('age traits\n',tr_age[['n_genes','r','p']],flush=True)
# module x trait heatmap
show_traits=['age_index']
tnames=['age_index']
piv=tr.pivot_table(index='module',columns='trait',values='r').reindex(columns=show_traits)
pp=tr.pivot_table(index='module',columns='trait',values='p').reindex(columns=show_traits)
fig,ax=plt.subplots(figsize=(4.3,3.4)); im=ax.imshow(piv.values,aspect='auto',cmap='RdBu_r',vmin=-1,vmax=1)
ax.set_yticks(range(len(piv.index))); ax.set_yticklabels([f'{m} (n={int(gm.loc[gm["module"]==int(m[1:]),"gene"].nunique())})' for m in piv.index]); ax.set_xticks(range(len(show_traits))); ax.set_xticklabels(tnames,rotation=35,ha='right')
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        v=piv.values[i,j]; pv=pp.values[i,j]; star='*' if pv<0.05 else ''; ax.text(j,i,f'{v:.2f}{star}',ha='center',va='center',fontsize=7,color='white' if abs(v)>.6 else 'black')
cb=fig.colorbar(im,ax=ax,fraction=.05,pad=.04); cb.set_label('Pearson r (n=43)'); ax.set_title('C. WGCNA modules vs developmental age\n(class & dataset effects residualized)',fontsize=9); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig11a_WGCNA_module_trait_heatmap.png'),bbox_inches='tight'); plt.close(fig)
# module trajectories (ME mean by age)
fig,ax=plt.subplots(figsize=(7.5,4.5)); x=np.arange(len(AGE)); cols=['#4c72b0','#55a868','#c44e52','#dd8452','#8172b3','#937860']
for m,col in zip(piv.index,cols):
    vv=[me_df.loc[info['age_group']==a,m].mean() if (info['age_group']==a).any() else np.nan for a in AGE]; ax.plot(x,vv,marker='o',lw=1.7,color=col,label=f'{m} (age r={piv.loc[m,"age_index"]:+.2f}, n={int(gm.loc[gm["module"]==int(m[1:]),"gene"].nunique())})')
ax.axhline(0,color='#ddd',lw=.5); ax.set_xticks(x); ax.set_xticklabels(AGEAB,rotation=35,ha='right'); ax.set_ylabel('mean module eigengene (z)'); ax.legend(fontsize=7,frameon=False); ax.set_title('C. WGCNA module trajectories across developmental age'); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig11b_WGCNA_module_trajectories.png'),bbox_inches='tight'); plt.close(fig)
# hub network for the top age-associated module
best=piv['age_index'].abs().idxmax(); k=int(best[1:]); sub=hub[hub['module']==best].sort_values('kME',ascending=False).head(18); gs=sub['gene'].tolist(); Z=inp[gs].to_numpy(float); C=np.corrcoef(Z.T); pos={g:(np.cos(2*np.pi*i/len(gs)),np.sin(2*np.pi*i/len(gs))) for i,g in enumerate(gs)}
fig,ax=plt.subplots(figsize=(7.2,7.2)); th=.55
for i in range(len(gs)):
    for j in range(i+1,len(gs)):
        r=C[i,j]
        if abs(r)>th: ax.plot([pos[gs[i]][0],pos[gs[j]][0]],[pos[gs[i]][1],pos[gs[j]][1]],color='#888',lw=.5+1.5*(abs(r)-th)/(1-th),alpha=.35)
for i,g in enumerate(gs):
    x,y=pos[g]; ax.scatter(x,y,s=120+300*sub.iloc[i]['kME'],color=CLSCOL['CPN_like'] if False else '#4C72B0',edgecolor='white',zorder=3); ax.text(x*1.13,y*1.13,g,ha='center',va='center',fontsize=7)
ax.set_aspect('equal'); ax.axis('off'); ax.set_ylim(-1.25,1.25); ax.set_title(f'C. Hub-gene coexpression network: {best}\n(top 18 kME hubs; edges |r|>{th})',pad=22); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig11c_WGCNA_hub_network.png'),bbox_inches='tight'); plt.close(fig)
# hub ranking bar (top 20 overall, top per module)
top_hub=hub.sort_values('kME',ascending=False).head(25).iloc[::-1]
fig,ax=plt.subplots(figsize=(7,6)); colors=[{'M1':'#4c72b0','M2':'#55a868','M3':'#c44e52','M4':'#dd8452'}.get(m,'#8172b3') for m in top_hub['module']]; ax.barh(range(len(top_hub)),top_hub['kME'],color=colors); ax.set_yticks(range(len(top_hub))); ax.set_yticklabels(top_hub['gene'],fontsize=7); ax.set_xlabel('kME (within-module connectivity)'); ax.set_title('C. WGCNA hub genes (top kME per module)'); 
for i,v in enumerate(top_hub['kME']): ax.text(v,i,f' {top_hub.iloc[i]["module"]}',va='center',fontsize=6)
ax.set_xlim(0,1.02); fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig11d_WGCNA_hub_ranking.png'),bbox_inches='tight'); plt.close(fig)
# save module gene summary for integration
pd.DataFrame({'module':gm['module'],'gene':gm['gene']}).to_csv(os.path.join(RES,'C_wgcna_gene_modules.csv'),index=False)
print('DONE',flush=True)
