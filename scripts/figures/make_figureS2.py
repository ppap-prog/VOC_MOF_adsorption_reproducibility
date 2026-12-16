"""Plot the two matched cohorts and compile Table S9 from the supplied fits and paired intervals."""
from vector_panels import ROOT,DATA,OUT
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import pandas as pd
from pathlib import Path
import os
if os.getenv("FIGURE_FONT_DIR"):
    for font in Path(os.environ["FIGURE_FONT_DIR"]).glob("*.ttf"):fm.fontManager.addfont(str(font))
mpl.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','Liberation Serif','DejaVu Serif'],'font.size':9,'pdf.fonttype':42,'axes.edgecolor':'#b0bec5','text.color':'#27343b','axes.labelcolor':'#27343b','xtick.color':'#455963','ytick.color':'#455963'})
src=Path(os.getenv('ABLATION_DATA', ROOT/'data/modeling/ablation'))
full=pd.read_csv(src/'descriptor_representation_metrics.csv',float_precision='round_trip')
paired=pd.read_csv(src/'matched_ablation_bootstrap_intervals.csv',float_precision='round_trip')
guests=['hcho','benzene','toluene']
labels=['HCHO','benzene','toluene']
models=['generalized_metal_chemistry','geometry_connectivity','chemistry_connectivity']
full['label']=full.label.replace({'Base + metal':'Base + metal chemistry','Base + metal + charge':'Base + metal chemistry + charge'})
def sheet(name,df):
    suffix={'A':'full_cohort_metrics','B':'matched_128','C':'uncertainty_screen_117'}[name[0]]
    df.to_csv(OUT/f'TableS9{name[0]}_{suffix}.csv', index=False)
sheet('A Full cohort',full[['VOC','label','n_features','n','R2','MAE','rho']].rename(columns={'label':'Representation','R2':'R²','rho':'Spearman ρ'}).replace({'hcho':'HCHO'}))
fig,axes=plt.subplots(1,2,figsize=(7.17,2.82))
fig.subplots_adjust(left=.116,right=.976,bottom=.235,top=.755,wspace=.40)
for j,cohort in enumerate(['matched_128','uncertainty_screen_117']):
    ax=axes[j];p=paired[(paired.cohort==cohort)&paired.VOC.isin(guests)]
    p.to_csv(OUT/f'FigureS2_{cohort}.csv',index=False)
    idx=p.set_index(['VOC','statistic'])
    rows=[]
    for i,v in enumerate(guests):
        rec=[labels[i]]+[idx.loc[(v,m),'estimate'] for m in models]
        for k,stat in enumerate(['chemistry_removal_loss','geometry_removal_loss','loss_contrast']):
            a,l,u=idx.loc[(v,stat),['estimate','p025','p975']]
            rec.append(f'{a:.3f} ({l:.3f}–{u:.3f})'.replace('-','−'))
            if k==2:continue
            color=['#bc6176','#467c99'][k]
            ax.errorbar(a,2-i+.135-k*.27,xerr=[[a-l],[u-a]],fmt=['o','s'][k],color=color,capsize=2.7,lw=1.35,ms=5,mec='white',mew=.85,label=['Chemistry removed','Geometry removed'][k] if i==0 else None)
        rows.append(rec)
    sheet(['B Matched 128','C Screened 117'][j],pd.DataFrame(rows,columns=['VOC','R² primary36','R² geometry + connectivity','R² chemistry + connectivity','Chemistry-removal loss (95% CI)','Geometry-removal loss (95% CI)','Loss contrast (95% CI)']))
    ax.set(xlim=(-.2,1),ylim=(-.5,2.5),yticks=[2,1,0],yticklabels=['HCHO','Benzene','Toluene'],xlabel='Loss in family-blocked OOF R²')
    ax.axvline(0,c='#7c898c',lw=.8,ls='--');ax.grid(axis='x',lw=.35,color='#dce3e6')
    ax.set_axisbelow(True);ax.spines[['left','right','top']].set_visible(False);ax.tick_params(axis='y',length=0)
    ax.set_title(['Matched cohort (n = 128)','Uncertainty screen (n = 117)'][j],fontsize=10,weight='bold',pad=6)
    ax.text(-.255,1.05,'ab'[j],weight='bold',fontsize=13,transform=ax.transAxes)
fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False)
for ext in ['pdf','png']:fig.savefig(OUT/('FigureS2.'+ext),dpi=600)
