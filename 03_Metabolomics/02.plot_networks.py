"""Reconstructed plotting script for the archived 22- and 9-edge panels.
Uses identifiers and node positions from layout.tsv and values from the new analysis.
No screenshot pixels are used. The source PNG/PDF/SVG exports are in 02_original.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / '04_reproduced'
STEROIDS = 'Steroids and steroid derivatives'
STEROID, OTHER, HUB = '#f5b1b5', '#aed7e5', '#a8d5e2'
STROKE, EDGE, LABEL = '#151515', '#b8b8b8', '#11118c'
KEY = ['ion_mode','metabolite_id']
TITLES = {'3D':'Positive association (global FDR)',
          '7D':'Positive association (post hoc focused analysis)'}

def legend(ax, code):
    # Layout in points on a 1008 x 720 canvas, following the archived editable SVGs.
    x, y, step = ((396.571875,640.38465,17.01375) if code=='3D' else (355.581562,655.518,18.21375))
    entries=[('Steroid-related annotated feature',STEROID)]
    if code=='3D':
        entries.append(('Other annotated feature', OTHER))
    entries.append((TITLES[code],None))
    for label,color in entries:
        if color is None:
            ax.plot([x-12,x+12],[y,y],lw=1.5,c=EDGE)
        else:
            ax.plot(x,y,marker='o',markersize=12,mec=STROKE,mew=1.2,mfc=color,ls='none')
        ax.text(x+21.6,y+4.2,label,size=12,ha='left',va='baseline')
        y += step

def plot_all(table, dest):
    dest.mkdir(exist_ok=True,parents=True)
    layout=pd.read_csv(HERE/'layout.tsv',sep='\t',encoding='utf-8-sig')
    plt.rcParams.update({'font.family':'DejaVu Serif','svg.fonttype':'none',
                         'pdf.fonttype':42,'svg.hashsalt':'A23reconstruction'})
    for code,n in [('3D',22),('7D',9)]:
        inp=table[table.panel.eq('Figure '+code)]
        plan=layout.loc[layout.panel.eq(code),KEY+['x_pt','y_pt']]
        pts=plan.merge(inp,on=KEY,how='left',validate='one_to_one')
        qcol='corr_q_global' if code=='3D' else 'corr_q_steroid_family'
        valid=(pts.r.gt(0.7) & pts.metabolite_q.lt(0.05) & pts[qcol].lt(0.05) &
               pts.viral_feature.eq('A23_k149_1012'))
        if len(pts)!=n or len(inp)!=n or not valid.all() or pts.Class.eq(STEROIDS).sum()!=(14 if code=='3D' else 9):
            raise ValueError('Figure membership or positive edge criteria differ from archived '+code)
        fig=plt.figure(figsize=(14,10),facecolor='white')
        ax=fig.add_axes([0,0,1,1],xlim=(0,1008),ylim=(720,0))
        ax.set_axis_off()
        cx,cy=485.932075,(325.017391 if code=='3D' else 357.237209)
        pad=18.067925 if code=='3D' else 19.874717
        for row in pts.itertuples():
            x,y=row.x_pt,row.y_pt
            ax.plot([cx,x],[cy,y],color=EDGE,lw=1.5,zorder=1)
            text=row.display_label.replace('- ','-\n')
            if abs(x-cx)<1:
                xt,yt,align=x,y-31.6465,'center'
            elif x>cx:
                xt,yt,align=x+pad,y,'left'
            else:
                xt,yt,align=x-pad,y,'right'
            ax.text(xt,yt,text,size=14,va='center',ha=align,linespacing=1.05,color=LABEL,zorder=4)
        for flag,color in [(True,STEROID),(False,OTHER)]:
            subset=pts[pts.Class.eq(STEROIDS)==flag]
            if len(subset):
                ax.scatter(subset.x_pt,subset.y_pt,s=500,c=color,edgecolors=STROKE,lw=1.5,zorder=2)
        ax.scatter(cx,cy,s=2100,c=HUB,edgecolors=STROKE,lw=1.7,zorder=3)
        ax.text(cx,cy,'A23_k149_1012',fontsize=17,fontweight='bold',color='#d60000',
                va='center',ha='center',zorder=5)
        legend(ax,code)
        for ext in ['svg','pdf','png']:
            fig.savefig(dest/f'Fig{code}_reproduced.{ext}',dpi=300,facecolor='white')
        plt.close(fig)

if __name__=='__main__':
    plot_all(pd.read_csv(OUT/'plotted_edges_recomputed.tsv',sep='\t',encoding='utf-8-sig'),
             OUT/'plots')
