"""Preserve the marginal plots and ranked descriptors; draw the ablation panel and densities."""
from vector_panels import OUT, ROOT, DATA, layer, el, line, label, write
import pandas as pd
import numpy as np
from scipy.stats import gaussian_kde
guests=['hcho','benzene','toluene']
colors=['#cc7687','#649eb5','#599d8b']
keys=['geometry_connectivity','chemistry_connectivity','base','generalized_metal_chemistry','charge_augmented']
def symbol(g,x,y,i,c,r=2.05):
    if i==2:
        el(g,'circle',cx=x,cy=y,r=r,fill='white',stroke=c,stroke_width=.9)
    else:
        coords=[[(-1,1),(0,-1.15),(1,1)],[(-.89,-.89),(.89,-.89),(.89,.89),(-.89,.89)],[],[(0,-1.2),(1.2,0),(0,1.2),(-1.2,0)],[(-1,-.65),(1,-.65),(0,1.15)]][i]
        el(g,'polygon',points=' '.join(f'{x+a*r},{y+b*r}' for a,b in coords),fill=c)
def panel_b(root):
    g=el(root,'g',id='ablation')
    df=pd.read_csv(DATA/'Figure4/Figure4b_descriptor_representation_metrics.csv').set_index(['VOC','feature_set'])
    X=lambda v:58+190*(v+.3)/1.05
    ink='#455963'
    for x,t in [(33,'Grouped ablation'),(154,'Feature enrichment')]:
        label(g,x,208,t,7.65,True)
    for i,(x,t) in enumerate(zip([16,79,146,173,211],['Geometry + conn.','Chemistry + conn.','Base','+ metal','+ charge†'])):
        symbol(g,x,215,i,ink,2.3);label(g,x+4,217.3,t,6.95)
    line(g,140,202,140,218)
    for j in range(3):
        el(g,'rect',x=58,y=221+j*21,width=190,height=7.6,fill='#f1f5f7')
    for v in [-.3,-.15,0,.15,.30,.45,.60,.75]:
        x=X(v)
        label(g,x,292,('0' if v==0 else f'{v:.2f}'.replace('-','−')),7.3,anchor='middle')
    for j,v in enumerate(guests):
        y=230.5+j*21
        label(g,54,y+2.6,'HCHO' if not j else v.title(),8.3,anchor='end',color=ink)
        for i,dy in enumerate([-7.1,-3.2,1,5,9]):
            x=X(df.at[(v,keys[i]),'R2'])
            symbol(g,x,y+dy,i,colors[j],1.9)
    line(g,58,283,248,283)
    label(g,153,303,'Family-blocked OOF R²',9,anchor='middle')
def densities(root):
    s=pd.read_csv(ROOT/'data/modeling/oof_shap_values.csv')
    k=['VOC','canonical_mof_id','fold']
    assert len(s)==14400 and s.groupby(k).feature.nunique().eq(36).all()
    a=s.assign(magnitude=s.signed_SHAP.abs()).groupby(k+['feature_group']).magnitude.sum().unstack()
    shares=a.div(a.sum(axis=1),axis=0)
    assert len(a)==400 and np.allclose(shares.sum(axis=1),1)
    shares.to_csv(OUT/'Figure4c_sample_level_shap_group_shares.csv')
    for j,v in enumerate(guests):
        glob=a.loc[v].mean();glob=glob/glob.sum()
        key='chemistry' if not j else 'geometry'
        print(v,glob[key]*100)
        assert round(glob[key]*100,1)==[69.2,74.7,76.5][j]
        axes=root.find(f'.//*[@id="axes_{11+j}"]')
        base=239.811024+21.543307*j
        xs=np.linspace(0,1,320)
        for i,col in enumerate(['connectivity','geometry','chemistry']):
            z=gaussian_kde(shares.loc[v,col])(xs)
            # Scale each curve to unit peak. Compare horizontal shares only, never heights.
            y=base-12.2*z/z.max()
            x=317.480315+182.834646*xs
            path='M '+' L '.join(f'{u:.5f} {w:.5f}' for u,w in zip(x,y))
            axes.find(f'.//*[@id="line2d_{91+14*j+i}"]')[0].set('d',path)
            group=axes.find(f'.//*[@id="FillBetweenPolyCollection_{1+3*j+i}"]')
            group.clear()
            el(group,'path',d=path+f' L {x[-1]} {base} L {x[0]} {base} Z',fill=['#8c969a','#5e7c94','#b06e7e'][i],fill_opacity=[.16,.27,.26][i])
        xx=317.480315+182.834646*glob[key]
        axes.find(f'.//*[@id="line2d_{94+14*j}"]')[0].set('d',f'M {xx} {base} v -18.1417')
        for t in axes.iter():
            if (t.text or '').strip().endswith('%'):t.text=f'{glob[key]:.1%}'
if __name__=='__main__':
    root=layer(4);panel_b(root);densities(root);write(root,'Figure4')
