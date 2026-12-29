# SFARI / developmental candidate / co-disease intersections and Venn-like figures.
import os, sys, itertools
sys.path.insert(0, r'E:\User\文档\deepseek-harness\default-workspace\_work\pydeps')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
BASE=r'F:\2.实验结果\1.Perturb Gene Screening'; OUT=r'E:\User\文档\deepseek-harness\default-workspace\perturb_review_work\SFARI_intersection'; os.makedirs(OUT,exist_ok=True)
SF=os.path.join(BASE,'SFARI_mouse_full_annotations_with_GO_AXON(1).csv'); DEV=os.path.join(BASE,'Develop 3 cortex','developmental_279_gated_genes.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'axes.linewidth':0.7,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600,'figure.dpi':150})
# ---------- data ----------
s=pd.read_csv(SF,low_memory=False); d=pd.read_csv(DEV); s['u']=s['Gene'].astype(str).str.upper(); d['u']=d['gene'].astype(str).str.upper()
D=set(d['u']); S=set(s['u']); DIS=['Epilepsy','ID','ACC','Autism','Cerebral_Palsy','NCARS']; DISAB={'Epilepsy':'Epilepsy','ID':'Intellectual disability','ACC':'ACC','Autism':'Autism','Cerebral_Palsy':'Cerebral palsy','NCARS':'NCARS'}
s['any_disease']=(s[DIS].sum(axis=1)>0).astype(int)
GO=set(s.loc[s['GO_AXON']==1,'u']); ADH=set(s.loc[s['AxonOrAdhesion']==1,'u'])
I=D&S; print('sets',len(D),len(S),len(I),len(GO),len(D&GO),len(I&GO),len(D&ADH),len(I&ADH),flush=True)
# ---------- tables ----------
x=s[s['u'].isin(D)].copy(); dm=d.set_index('u')
x['developmental_gene']=x['u']; x['dev_best_class']=x['u'].map(dm['best_class']); x['dev_address_rank']=x['u'].map(dm['address_gated_rank']); x['dev_address_score']=x['u'].map(dm['address_score']); x['dev_validated_strong']=x['u'].map(dm['validated_strong'])
cols=['Gene','gene-name','gene-score','syndromic','number-of-reports','genetic-category','developmental_gene','dev_best_class','dev_address_rank','dev_address_score','dev_validated_strong']+DIS+['Disease_overlap_count','GO_AXON','AxonOrAdhesion']
out=x[cols].rename(columns={'Gene':'SFARI_gene'}).sort_values(['Disease_overlap_count','dev_address_rank'],ascending=[False,True]); out.to_csv(os.path.join(OUT,'SFARI_overlap_73_genes.csv'),index=False)
rows=[]
for c in DIS:
    sc=set(s.loc[s[c]==1,'u']); dc=I&sc; rows.append({'disease':c,'disease_label':DISAB[c],'SFARI_genes':len(sc),'SFARI_pct_of_1230':100*len(sc)/len(S),'dev279_SFARI_genes':len(dc),'dev279_SFARI_pct_of_73':100*len(dc)/len(I),'dev279_SFARI_genes_of_all279':len(D&sc)})
cnt=pd.DataFrame(rows); cnt.to_csv(os.path.join(OUT,'SFARI_disease_overlap_summary.csv'),index=False)
pat=x[DIS].astype(int).astype(str).agg(''.join,axis=1); pt=x.assign(pattern=pat).groupby('pattern').agg(n=('u','size'),genes=('u',lambda z:';'.join(sorted(z)))).reset_index().sort_values('n',ascending=False); pt.insert(1,'diseases',pt['pattern'].map(lambda p:' + '.join([DIS[i] for i,v in enumerate(p) if v=='1']) or 'none')); pt.to_csv(os.path.join(OUT,'SFARI_73_disease_patterns.csv'),index=False)
allpat=s[DIS].astype(int).astype(str).agg(''.join,axis=1).value_counts(); allpat.to_csv(os.path.join(OUT,'SFARI_1230_disease_patterns.csv'))
# summary
sm=pd.DataFrame([
 {'set':'Developmental_gated','n':len(D)}, {'set':'SFARI','n':len(S)}, {'set':'Dev∩SFARI','n':len(I)},
 {'set':'Dev∩SFARI∩GO_AXON','n':len(I&GO)}, {'set':'Dev∩SFARI∩AxonOrAdhesion','n':len(I&ADH)},
 {'set':'Dev∩GO_AXON','n':len(D&GO)}, {'set':'SFARI∩GO_AXON','n':len(GO)}, {'set':'SFARI∩AxonOrAdhesion','n':len(ADH)},
 {'set':'SFARI_any_disease','n':int(s['any_disease'].sum())}, {'set':'Dev∩SFARI_no_disease','n':int((I & set(s.loc[s['any_disease']==0,'u'])).__len__())},
 {'set':'Dev∩SFARI_high_confidence_score1_2','n':int(x['gene-score'].isin([1,2]).sum())}, {'set':'Dev∩SFARI_score1','n':int((x['gene-score']==1).sum())}])
sm.to_csv(os.path.join(OUT,'SFARI_intersection_summary.csv'),index=False)
# ---------- Venn helpers ----------
def venn2():
    fig,ax=plt.subplots(figsize=(7.0,5.8)); ax.set_xlim(-1.75,1.75); ax.set_ylim(-1.55,1.75); ax.axis('off')
    a=Circle((-0.48,0.0),0.92,facecolor='#4C78A8',edgecolor='#2C5B8A',alpha=.28,lw=1.4); b=Circle((0.48,0.0),0.92,facecolor='#F58518',edgecolor='#C66A10',alpha=.28,lw=1.4); ax.add_patch(a); ax.add_patch(b)
    ax.text(-.55,0.26,f'{len(D):,}\nDevelopmental\n279 gated',ha='center',va='center',fontsize=10,fontweight='bold',color='#1F3B57'); ax.text(.55,.26,f'{len(S):,}\nSFARI genes',ha='center',va='center',fontsize=10,fontweight='bold',color='#6B3A08'); ax.text(0,0.02,f'{len(I)}\noverlap',ha='center',va='center',fontsize=11,fontweight='bold',color='#222222')
    ax.text(0,1.46,'Developmental address candidates ∩ SFARI',ha='center',va='center',fontsize=12,fontweight='bold')
    ax.text(0,-1.22,f'Overlap = {len(I)} genes: {100*len(I)/len(D):.1f}% of developmental gated (279); {100*len(I)/len(S):.1f}% of SFARI (1,230).',ha='center',va='center',fontsize=7.2)
    ax.text(0,-1.42,'Symbols matched case-insensitively (mouse-like developmental list vs SFARI uppercase symbols); no ortholog translation.',ha='center',va='center',fontsize=6.2,color='#555555')
    fig.tight_layout(); fig.savefig(os.path.join(OUT,'Fig01_Venn_developmental279_SFARI.png'),bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig01_Venn_developmental279_SFARI.pdf'),bbox_inches='tight'); plt.close(fig)
def venn3():
    G=GO
    fig,ax=plt.subplots(figsize=(7.4,6.0)); ax.set_xlim(-1.7,1.7); ax.set_ylim(-1.65,1.75); ax.axis('off')
    A=Circle((-.48,.26),.92,facecolor='#4C78A8',edgecolor='#2C5B8A',alpha=.24,lw=1.2); B=Circle((.48,.26),.92,facecolor='#F58518',edgecolor='#C66A10',alpha=.24,lw=1.2); C=Circle((0,-.56),.92,facecolor='#54A24B',edgecolor='#2F6B2A',alpha=.22,lw=1.2)
    for c in [A,B,C]: ax.add_patch(c)
    # region counts: D=dev, S=SFARI, G=GO_AXON; G subset S
    ax.text(-.88,.45,f'{len(D-S):,}',ha='center',va='center',fontsize=10,fontweight='bold')
    ax.text(.88,.45,f'{len(S)-len(I)-len(G)+len(I&GO):,}',ha='center',va='center',fontsize=10,fontweight='bold')
    ax.text(0,0.66,f'{len(I-GO):,}',ha='center',va='center',fontsize=9.5,fontweight='bold')
    ax.text(-.42,-.18,'0',ha='center',va='center',fontsize=9.2,color='#777777')
    ax.text(.45,-.18,f'{len(G)-len(I&GO):,}',ha='center',va='center',fontsize=9.5,fontweight='bold')
    ax.text(0,.12,f'{len(I&GO):,}',ha='center',va='center',fontsize=11,fontweight='bold')
    ax.text(0,-1.07,'0',ha='center',va='center',fontsize=8.5,color='#777777')
    ax.text(-.48,1.05,'Developmental\n279 gated',ha='center',fontsize=9.5,fontweight='bold',color='#1F3B57'); ax.text(.48,1.05,'SFARI\n1,230',ha='center',fontsize=9.5,fontweight='bold',color='#6B3A08'); ax.text(0,-1.57,'GO_AXON\n257',ha='center',fontsize=9.5,fontweight='bold',color='#2F6B2A')
    ax.text(0,1.43,'Developmental candidates ∩ SFARI ∩ GO_AXON',ha='center',fontsize=12,fontweight='bold')
    ax.text(0,-1.82,'GO_AXON is a SFARI annotation column; all GO_AXON genes are SFARI genes. 25/73 Dev∩SFARI genes are GO_AXON.',ha='center',fontsize=6.5,color='#555555')
    fig.tight_layout(); fig.savefig(os.path.join(OUT,'Fig02_Venn_developmental279_SFARI_GO_AXON.png'),bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig02_Venn_developmental279_SFARI_GO_AXON.pdf'),bbox_inches='tight'); plt.close(fig)
venn2(); venn3()
# ---------- disease counts bar ----------
fig,ax=plt.subplots(figsize=(8.2,4.0)); y=np.arange(len(DIS))[::-1]; h=.36
allc=[int(s[c].sum()) for c in DIS]; ovc=[int((s.loc[s.u.isin(I),c]).sum()) for c in DIS]
ax.barh(y+h/2,allc,height=h,color='#9ECAE1',label=f'SFARI (n={len(S):,})',edgecolor='#4C78A8',lw=.4); ax.barh(y-h/2,ovc,height=h,color='#F58518',label=f'Dev∩SFARI (n={len(I)})',edgecolor='#C66A10',lw=.4)
ax.set_yticks(y); ax.set_yticklabels([DISAB[c] for c in DIS]); ax.set_xlabel('Number of genes'); ax.set_xlim(0,1250); ax.set_title('Co-disease overlap in SFARI and in the developmental ∩ SFARI set',loc='left',fontsize=9.5,fontweight='bold'); ax.legend(frameon=False,fontsize=7,loc='lower right')
for yy,a,b in zip(y,allc,ovc): ax.text(a+8,yy+h/2,str(a),va='center',fontsize=6.8); ax.text(b+8,yy-h/2,str(b),va='center',fontsize=6.8)
fig.tight_layout(); fig.savefig(os.path.join(OUT,'Fig03_SFARI_disease_overlap_bar.png'),bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig03_SFARI_disease_overlap_bar.pdf'),bbox_inches='tight'); plt.close(fig)
# ---------- UpSet-like exact disease patterns (73) ----------
# top patterns; short labels
short={'Epilepsy':'Epi','ID':'ID','ACC':'ACC','Autism':'ASD','Cerebral_Palsy':'CP','NCARS':'NCARS'}
pt2=pt.copy().sort_values('n',ascending=False).reset_index(drop=True)
fig=plt.figure(figsize=(10.5,5.2)); gs=fig.add_gridspec(2,1,height_ratios=[1.25,1.0],hspace=.08); axb=fig.add_subplot(gs[0]); axm=fig.add_subplot(gs[1])
n=len(pt2); xx=np.arange(n); axb.bar(xx,pt2['n'],color='#F58518',edgecolor='#C66A10',lw=.5,width=.7)
for i,v in enumerate(pt2['n']): axb.text(i,v+.6,str(v),ha='center',fontsize=7)
axb.set_ylabel('Genes'); axb.set_xticks([]); axb.set_xlim(-.6,n-.4); axb.set_ylim(0,max(pt2['n'])*1.18); axb.spines[['top','right','bottom']].set_visible(False); axb.set_title(f'Exact co-disease patterns among the {len(I)} Dev∩SFARI genes',loc='left',fontsize=9.5,fontweight='bold')
for j,c in enumerate(DIS):
    yy=len(DIS)-1-j; axm.plot([-.6,n-.4],[yy,yy],color='#e5e5e5',lw=.5,zorder=0)
    for i in range(n):
        on=pt2.loc[i,'pattern'][DIS.index(c)]=='1'; axm.scatter(i,yy,s=58 if on else 16,color='#333333' if on else '#d9d9d9',zorder=3)
axm.set_yticks(range(len(DIS))); axm.set_yticklabels([short[c] for c in DIS]); axm.set_xticks(xx); axm.set_xticklabels([p.replace(' + ','\n+ ') for p in pt2['diseases']],fontsize=6,rotation=0); axm.set_xlim(-.6,n-.4); axm.set_ylim(-.6,len(DIS)-.4); axm.spines[['top','right','left','bottom']].set_visible(False); axm.tick_params(axis='y',length=0); axm.tick_params(axis='x',length=0,pad=2)
fig.tight_layout(); fig.savefig(os.path.join(OUT,'Fig04_SFARI_73_disease_pattern_upset.png'),bbox_inches='tight'); fig.savefig(os.path.join(OUT,'Fig04_SFARI_73_disease_pattern_upset.pdf'),bbox_inches='tight'); plt.close(fig)
print('DONE_SFARI',flush=True)
print(cnt.to_string(index=False),flush=True)
print(out[['SFARI_gene','gene-score','dev_best_class','GO_AXON','AxonOrAdhesion']+DIS].head(20).to_string(index=False),flush=True)
