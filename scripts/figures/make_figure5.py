"""Read guest flags from POSCAR_initial and coordinates solely from POSCAR_final."""
from pathlib import Path
from vector_panels import OUT
import hashlib, itertools
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/'data/figures'
DFT=ROOT/'dft'
systems=['DITJOH/HCHO','DITJOH/benzene/bader_analysis_configuration','EBIZUN/HCHO','EBIZUN/benzene']
def geometry(folder):
    initial,final=[DFT/folder/('POSCAR_'+step) for step in ['initial','final']]
    a,b=[f.read_text().splitlines() for f in [initial,final]]
    cell=np.array([r.split() for r in b[2:5]],float)*float(b[1])
    def labels(lines):
        return np.repeat([s.strip('/') for s in lines[5].split()],list(map(int,lines[6].split())))
    elem=labels(b)
    assert np.array_equal(labels(a),elem)
    guest=np.array([r.split()[3:6]==['T']*3 for r in a[9:9+len(elem)]])
    i=8 if b[7].lower().startswith('s') else 7
    assert b[i].lower().startswith('d')
    frac=np.array([s.split()[:3] for s in b[i+1:i+1+len(elem)]],float)
    images=np.array(list(itertools.product(range(-1,2),repeat=3)))
    def near(f):
        # Search neighboring translations in Cartesian space, also for skew cells.
        r=(f[:,None,:]-np.rint(f[:,None,:])+images)@cell
        return r[np.arange(len(r)),np.linalg.norm(r,axis=2).argmin(1)]
    ring='benzene' in folder
    m='Zr' if 'DITJOH' in folder else 'Cu'
    g=elem[guest]; h=elem[~guest]
    ref='C' if ring else 'O'
    ids=g==ref
    assert ids.sum()==(6 if ring else 1)
    origin=frac[guest][ids][0]
    pos=near(frac[guest]-origin)
    center=pos[ids].mean(0)
    pos-=center
    host=near(frac[~guest]-origin-center@np.linalg.inv(cell))
    metal=np.argmin(np.where(h==m,np.linalg.norm(host,axis=1),np.inf))
    main=np.linalg.norm(host[metal])
    mask=np.ones(len(h),bool) if ring else h==('O' if m=='Zr' else 'H')
    other=cdist(pos[ids],host[mask]).min()
    return pos,g,host,h,metal,main,other
def check():
    ref=pd.read_csv(DFT/'summaries/key_distances.csv')
    energies=pd.read_csv(DFT/'summaries/adsorption_energies.csv')
    rows=[];sources=[]; all_geo=[]
    for path in systems:
        mof,voc=path.split('/')[:2]
        geo=geometry(path); all_geo.append(geo)
        sub=ref[(ref.MOF==mof)&(ref.VOC.str.lower()==voc.lower())]
        def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
        files=[DFT/path/('POSCAR_'+s) for s in ('initial','final')]
        registry=pd.read_csv(ROOT/'manifests/release_manifest.csv').set_index('relative_path')
        for f in files: assert registry.at[f.relative_to(ROOT).as_posix(),'sha256']==sha(f)
        role='bader_analysis_configuration' if 'bader_analysis_configuration' in path else 'lowest_energy_configuration'
        energy=energies[(energies.MOF==mof)&(energies.VOC.str.lower()==voc.lower())&(energies.configuration==role)].value.item()
        definition=('O' if voc=='HCHO' else 'Unwrapped six-carbon centroid')+' to nearest '+('Zr' if mof=='DITJOH' else 'Cu')+' (minimum image)'
        sources.append(['5c',mof,voc,role,files[1].relative_to(ROOT).as_posix(),f'{energy:.8f}',definition,geo[-2],files[0].relative_to(ROOT).as_posix(),*map(sha,files)])
        for j,dist in enumerate(geo[-2:]):
            row=sub[sub.record_type.str.endswith(('-Cu','-Zr'))==(j==0)].iloc[0]
            rows.append([mof,voc,row.record_type,dist,row.value,abs(row.value-dist)])
            print(rows[-1])
            if abs(row.value-dist)>.02: raise ValueError('Coordinate distance differs by more than 0.02 Å')
    pd.DataFrame(rows,columns=['MOF','VOC','contact','distance_A','reference_A','absolute_difference_A']).to_csv(OUT/'Figure5_local_distances.csv',index=False)
    pd.DataFrame(sources,columns=['panel','MOF','guest','configuration_role','coordinate_source_file','Eads_eV','distance_definition','calculated_distance_A','guest_flags','initial_sha256','final_sha256']).to_csv(OUT/'Figure5_local_environment_sources.csv',index=False)
    return all_geo

from vector_panels import el,line,label,layer,write
palette=dict(Zr='#508f8a',Cu='#b98355',C='#525961',O='#c7756f',H='#fafbfc',N='#6086ae')
cov=dict(Zr=1.75,Cu=1.32,C=.76,O=.66,H=.31,N=.71)
def unit(v):return v/np.linalg.norm(v)
def edges(coords,sp):
    return [(i,j) for i,j in itertools.combinations(range(len(sp)),2)
            if not (sp[i] in ('Zr','Cu') and sp[j] in ('Zr','Cu')) and np.linalg.norm(coords[i]-coords[j])<1.14*(cov[sp[i]]+cov[sp[j]])]
def draw(root,geo,k):
    p,g,h,s,m,d,_=geo
    center=np.array([292.4+123.7*(k%2),196.6+61.0*(k//2)])
    # Rigid camera orientation relative to the guest plane and metal approach.
    n=unit(np.cross(p[1]-p[0],p[2]-p[0]))
    axis=unit(h[m])
    if n@axis<0:n=-n
    across=unit(np.cross(n,axis))
    tilt,yaw,roll=[(-.1,.42,-.15),(-.31,.58,-.36),(-.41,.2,.08),(-.31,.58,-.36)][k]
    n=unit(n+tilt*axis+yaw*across)
    x=unit(axis-n*(n@axis))
    y=unit(np.cross(n,x))
    x,y=x*np.cos(roll)+y*np.sin(roll),y*np.cos(roll)-x*np.sin(roll)
    view=np.stack([x,y,n],axis=1)
    scale=[6.05,5.05,5.8,5.4][k]
    shift=([.55,.36,.23,.29][k]*h[m]+.52*p.mean(0))
    def proj(c):return ((c-shift)@view)[:,:2]*scale+center
    a,b=proj(p),proj(h)
    # Local slab around the guest and the closest metal. Keep bonded fragments.
    mask=(abs(b-center)<[32.4,25.4]).all(1)&(abs((h-shift)@n)<4.8)
    mask[m]=True
    idx=np.where(mask)[0]
    bonds=[(idx[i],idx[j]) for i,j in edges(h[idx],s[idx])]
    atoms=set(sum(([i,j] for i,j in bonds),[]))|{m}
    # Remove isolated cut-edge pairs, retaining the nearest metal.
    connected={i:set() for i in atoms}
    for u,v in bonds:
        connected[u].add(v);connected[v].add(u)
    atoms={i for i in atoms if i==m or len(connected[i])>1 or any(len(connected[t])>1 for t in connected[i])}
    bonds=[(u,v) for u,v in bonds if u in atoms and v in atoms]
    print(k,len(atoms),'framework atoms',len(bonds),'framework bonds')
    group=el(root,'g',id=f'configuration_{k}')
    def ball(t,pos,sym,r):
        el(t,'circle',cx=pos[0],cy=pos[1],r=r,fill=palette[sym],stroke='#36434d',stroke_width=.37)
    bg=el(group,'g',opacity=.71)
    for i,j in bonds:
        line(bg,*b[i],*b[j],'#7d8992',.88,stroke_linecap='round')
    for i in sorted(atoms,key=lambda i:h[i]@n):
        if i!=m:ball(bg,b[i],s[i],dict(C=1.46,H=1.04,N=1.68,O=1.74,Zr=2.85,Cu=2.65)[s[i]])
    start=proj(np.zeros((1,3)))[0]
    line(group,*start,*b[m],'#6a7883',.55,stroke_dasharray='1.35 1.65')
    ball(group,b[m],s[m],3.25)
    for i,j in edges(p,g):
        v=unit(a[i]-a[j]);dv=np.array([-v[1],v[0]])
        double={g[i],g[j]}=={'C','O'}
        for shift2 in ([-.72,.72] if double else [0]):
            line(group,*(a[i]+shift2*dv),*(a[j]+shift2*dv),'#27333d',.9 if double else 1.32)
    for i in np.argsort(p@n):
        ball(group,a[i],g[i],{'C':2.42,'H':1.47,'O':2.83}[g[i]])
    label(group,center[0]+36.4,center[1]-2,('O' if len(g)==4 else 'Ring center')+'–'+s[m],7.45,color='#52616a')
    label(group,center[0]+36.4,center[1]+9.7,f'{d:.3f} Å',10,True)
if __name__=='__main__':
    configs=check()
    root=layer(5)
    for k,geo in enumerate(configs): draw(root,geo,k)
    write(root,'Figure5')
