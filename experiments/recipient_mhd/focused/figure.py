"""Plot the calibrated pulse and the trace-defined receiving bundle from both meshes."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from maps import GRIDS, receiver, trace
from search import DECIDING, family
from simulation import axis_values, magnetic, read, wrapped_y
from validate import packet_weights


def central_mask(root,grid,x,y):
    shape=GRIDS[grid]
    pre,post=[magnetic(read(root/grid/f,shape)) for f in ("frame013.bin","frame999.bin")]
    p=np.column_stack((x,np.zeros_like(x)))
    lower=trace(pre,p,4.13,0,.02);upper=trace(pre,p,4.13,6.,.02)
    old=(np.minimum((lower[:,0]-.225)**2,(lower[:,0]-.525)**2)[None,:]
         +wrapped_y(y[:,None]+lower[:,1])**2 < .59**2)
    was_c=(abs(upper[:,0]-.25)<.28)[None,:]&(abs(wrapped_y(y[:,None]+upper[:,1]-2.8))<.55)
    j,i=np.nonzero(~old & was_c)
    pts=np.column_stack((x[i],y[j]))
    lower=trace(post,pts,4.13,0,.02)
    core=(abs(lower[:,0]-.37)<=.14)&(abs(wrapped_y(lower[:,1]))<=.14)
    mask=np.zeros_like(old)
    mask[j[core],i[core]]=receiver(trace(post,pts[core],4.13,6.,.02))
    return mask


def draw(root,out):
    summary=json.loads((root/'selection.json').read_text())
    cfg=family()[summary['winner_index']]
    colors=['#236780','#a54e16']
    plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,
                         'font.size':10,'svg.fonttype':'none','svg.hashsalt':'recipient-calibration'})
    fig=plt.figure(figsize=(10.8,5.4),layout='constrained')
    a,b=fig.subplots(1,2,gridspec_kw={'width_ratios':(1.1,1)})
    # Determine the display window from the pulse and tagged cells alone.
    points=[]
    for g in DECIDING:
        m=np.load(root/f'{g}-q15-step0.02.npz')['maps'][0,0]
        j,i=np.nonzero(m)
        if len(i):
            x,y,_=axis_values(GRIDS[g]);points+=list(zip(x[i],y[j]))
    x0,y0,r1,r2,theta=cfg
    ex=np.hypot(r1*np.cos(theta),r2*np.sin(theta));ey=np.hypot(r1*np.sin(theta),r2*np.cos(theta))
    points.extend([(x0-ex,y0-ey),(x0+ex,y0+ey)])
    points=np.asarray(points)
    x=np.linspace(points[:,0].min()-.08,points[:,0].max()+.08,281)
    y=np.linspace(points[:,1].min()-.08,points[:,1].max()+.08,331)
    shape=GRIDS['finest']
    w=packet_weights(shape,cfg,np.array([4.13]))[0]
    xx,yy,_=axis_values(shape)
    # Show relative source intensity at its central slice. Rendering between
    # mesh centers is visual interpolation only. The score uses discrete energy.
    a.contourf(xx,yy,w/w.max(),levels=[.01,.10,.30,.60,1.001],
               colors=['#eeeef0','#d8dae0','#bdc0c9','#9398a5'])
    for g,col in zip(DECIDING,colors):
        mask=central_mask(root,g,x,y)
        if np.any(mask):
            a.contour(x,y,mask,levels=[.5],colors=[col],linewidths=.95)
    a.set(xlim=(x.min(),x.max()),ylim=(y.min(),y.max()),aspect='equal',xlabel='Source x',ylabel='Source y')
    a.set_title('Where does the pulse land?',fontsize=13,weight='bold',loc='left')
    a.legend(handles=[Patch(color='#bdc0c9',label='Pulse energy (finest mesh)'),
                      Line2D([],[],color=colors[0],label='New flux (48 × 60 × 64)'),
                      Line2D([],[],color=colors[1],label='New flux (64 × 72 × 80)')],
             fontsize=8,loc='best',framealpha=.9)
    names=['24 × 36 × 40','32 × 48 × 56','48 × 60 × 64','64 × 72 × 80']
    vals=[100*summary['original_grids_at_winner'][g]['strict_overlap'] for g in ('base','fine')]
    vals.extend(100*json.loads((root/f'validation-{g}.json').read_text())['q15_half_step']['strict_overlap'] for g in DECIDING)
    yy=np.arange(4)
    b.barh(yy,vals,color=['#a4adb1','#929ca0',*colors],height=.46)
    for yi,v in zip(yy,vals):
        b.text(v+.35,yi,f'{v:.2f}%',va='center',fontsize=10)
    b.axvline(20,color='#343e44',ls='--')
    b.text(20.4,-.42,'20% gate',fontsize=9,ha='right')
    b.set(xlim=(0,max(22.,max(vals)+4)),ylim=(3.6,-.75),yticks=yy,yticklabels=names,
          xlabel='Pulse energy on newly connected flux (%)')
    b.set_title('How much energy reaches it?',fontsize=13,weight='bold',loc='left')
    b.spines['left'].set_visible(False);b.tick_params(axis='y',length=0)
    fig.suptitle('Testing a focused probe of magnetic memory',weight='bold',fontsize=17)
    fig.savefig(out,metadata={'Date':None},bbox_inches='tight')
    out.write_text('\n'.join(l.rstrip() for l in out.read_text().splitlines())+'\n')
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    args=p.parse_args();draw(args.root,args.out)
