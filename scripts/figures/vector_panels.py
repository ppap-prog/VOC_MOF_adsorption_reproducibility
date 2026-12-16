"""Vector composition in typographic points. Requires librsvg 2, Cairo and Poppler."""
import ctypes as ct
import os, subprocess
from pathlib import Path
from xml.etree import ElementTree as ET
ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/'data/figures'
OUT=Path(os.getenv('FIGURE_OUTPUT','reproduced'))
OUT.mkdir(parents=True,exist_ok=True)
NS='http://www.w3.org/2000/svg'
ET.register_namespace('',NS)
ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
def layer(n):
    return ET.parse(DATA/f'layers/Figure{n}_fixed.svg').getroot()
def el(g,k,**attrs):
    return ET.SubElement(g,'{'+NS+'}'+k,{a.replace('_','-'):str(v) for a,v in attrs.items()})
def label(g,x,y,s,size=8,bold=False,anchor='start',color='#27343b'):
    el(g,'text',x=x,y=y,font_size=size,font_family='Times New Roman',font_weight=700 if bold else 400,text_anchor=anchor,fill=color).text=s
def line(g,x,y,X,Y,c='#aabac3',w=.55,**kw):
    el(g,'line',x1=x,y1=y,x2=X,y2=Y,stroke=c,stroke_width=w,**kw)
def write(root,name):
    svg=OUT/(name+'.svg');pdf=OUT/(name+'.pdf')
    ET.ElementTree(root).write(svg,encoding='utf-8',xml_declaration=True)
    c=ct.CDLL('libcairo.so.2');r=ct.CDLL('librsvg-2.so.2')
    P,D,S=ct.c_void_p,ct.c_double,ct.c_char_p
    def call(f,res,args,*v):
        f.argtypes=args;f.restype=res
        return f(*v)
    w,h=map(float,root.get('viewBox').split()[2:])
    handle=call(r.rsvg_handle_new_from_file,P,[S,P],bytes(svg),None)
    if not handle:raise RuntimeError(svg)
    call(r.rsvg_handle_set_dpi,None,[P,D],handle,72.)
    surface=call(c.cairo_pdf_surface_create,P,[S,D,D],bytes(pdf),w,h)
    ctx=call(c.cairo_create,P,[P],surface)
    box=(D*4)(0,0,w,h)
    if not call(r.rsvg_handle_render_document,ct.c_int,[P,P,P,P],handle,ctx,box,None):raise RuntimeError('SVG render')
    call(c.cairo_destroy,None,[P],ctx)
    call(c.cairo_surface_finish,None,[P],surface)
    call(c.cairo_surface_destroy,None,[P],surface)
    subprocess.run(['pdftoppm','-singlefile','-r','600','-png',str(pdf),str(OUT/name)],check=True)
