# Functional annotation via Enrichr (GO / KEGG / Reactome) for validated address candidates.
import os, time, json, requests, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BASE='/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery'; RES=os.path.join(BASE,'results'); FIG=os.path.join(BASE,'figures')
val=pd.read_csv(os.path.join(RES,'F_validation_summary.csv')); strong=val[val['validated_strong']]['gene'].tolist(); prov=pd.read_csv(os.path.join(RES,'F_provisional20_validation.csv'))['gene'].tolist()
print('strong',len(strong),'prov',len(prov),flush=True)
libs=['GO_Biological_Process_2023','GO_Molecular_Function_2023','GO_Cellular_Component_2023','KEGG_2021_Human','Reactome_2022']
def run(genes,tag):
    gl=sorted(set(g.upper() for g in genes if isinstance(g,str) and g and not g.startswith('Gm'))); out=[]
    try:
        r=requests.post('https://maayanlab.cloud/Enrichr/addList',files={'list':(None,'\n'.join(gl)),'description':(None,tag)},timeout=30); j=r.json(); uid=j.get('userListId')
        print(tag,'uid',uid,'n',len(gl),flush=True)
        for lib in libs:
            rr=requests.get('https://maayanlab.cloud/Enrichr/enrich',params={'userListId':uid,'backgroundType':lib},timeout=30); jj=rr.json(); rows=jj.get(lib,[])
            for row in rows[:100]:
                out.append({'gene_set':lib,'rank':row[0],'term':row[1],'p':row[2],'odds':row[3],'combined':row[4],'genes':row[5],'adjp':row[6]})
            print(tag,lib,len(rows),flush=True)
    except Exception as e: print('ERR',tag,str(e),flush=True)
    return pd.DataFrame(out)
res=[]
for tag,genes in [('strong',strong),('provisional20',prov)]:
    d=run(genes,tag); 
    if len(d): d.insert(0,'group',tag); res.append(d); d.to_csv(os.path.join(RES,f'G_enrichr_{tag}.csv'),index=False)
if res:
    allr=pd.concat(res,ignore_index=True); allr.to_csv(os.path.join(RES,'G_enrichr_all.csv'),index=False)
    # plot top GO BP terms for strong set
    x=allr[(allr['group']=='strong')&(allr['gene_set']=='GO_Biological_Process_2023')].drop_duplicates('term').sort_values('adjp').head(18).iloc[::-1]
    if len(x):
        fig,ax=plt.subplots(figsize=(9,6.2)); v=-np.log10(np.maximum(x['adjp'],1e-300)); ax.barh(range(len(x)),v,color='#55a868'); ax.set_yticks(range(len(x))); ax.set_yticklabels([t[:75] for t in x['term']],fontsize=7); ax.set_xlabel('-log10 adjusted p (Enrichr)'); ax.set_title('G. GO Biological Process enrichment: validated strong address candidates (n=%d)'%len(strong)); 
        for i,val in enumerate(v): ax.text(val+.05,i,f'{val:.1f}',va='center',fontsize=6)
        fig.tight_layout(); fig.savefig(os.path.join(FIG,'Fig14_GO_enrichment_validated_candidates.png'),bbox_inches='tight'); plt.close(fig)
    print('DONE',flush=True)
