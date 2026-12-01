"""Secondary local magnetic read on anchored receiver points selected without write labels."""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from simulation import fieldline, read, wrapped_y
from suite import DESIGNS, ARMS, HISTORIES, label


def eligible(a_pre,a_post,shape,points):
    original=fieldline(a_pre,shape,points,6,0,step=.035)
    current=fieldline(a_post,shape,points,6,0,step=.035)
    old=np.minimum((original[:,0]-.225)**2,(original[:,0]-.525)**2)+wrapped_y(original[:,1])**2<.59**2
    core=(abs(current[:,0]-.37)<=.14)&(abs(wrapped_y(current[:,1]))<=.14)
    return ~old&core


def templates(root):
    # Fixed wall coordinates. A numerical quadrature of one patch, not repeated experiments.
    X,Y=np.meshgrid(np.linspace(-.03,.53,25),np.linspace(2.25,3.35,51))
    points=np.c_[X.ravel(),Y.ravel()]
    masks={}
    for name in ('base','fine'):
        shape=DESIGNS[name][0];p=root/('cal-'+name+'-switch')
        masks[name]=eligible(read(p/'frame013.bin',shape),read(p/'frame999.bin',shape),shape,points)
    both=masks['base']&masks['fine']
    return {d:points[m] for d,m in masks.items()},points[both]


def audit(root,d,templates,shared):
    shape=DESIGNS[d][0]
    points=templates['fine' if d=='fine' else 'base']
    common=len(shared)
    starts=np.concatenate((points,shared))
    tables={}; fractions={}
    for arm in ARMS:
        terms=[]; coverage=[]
        for u,v,rev in HISTORIES:
            folder=root/d/label(arm,u,v,rev); late=read(folder/'frame999.bin',shape)
            local_end=fieldline(late,shape,starts,6,5.45,step=.015)
            terms.append(u*v*(1-2*rev)*(local_end-starts)/4)
            if arm=='switch':
                pre=read(folder/'frame013.bin',shape)
                eligible_mask=eligible(pre,late,shape,starts)
                coverage.append([eligible_mask[:len(points)].mean(),
                                 eligible_mask[len(points):].mean() if common else 0.])
        tables[arm]=np.sum(terms,axis=0)
        if coverage:
            fractions[arm]={k:[float(np.min(vals)),float(np.max(vals))]
                            for k,vals in zip(('grid','shared'),np.asarray(coverage).T)}
    effect=tables['switch']-tables['sham'];other=tables['off']-tables['sham']
    ans={"n_template":len(points),"n_shared":common,"eligible_in_signed_switch_range":fractions['switch']}
    for name,selection in [('grid',slice(0,len(points))),('shared',slice(len(points),None))]:
        if len(effect[selection])==0:continue
        for label_,values in [('switch_minus_sham',effect),('off_minus_sham',other),('switch_minus_off',effect-other)]:
            e=values[selection]
            ans[f'{name}_{label_}']={'mean_xy':np.mean(e,axis=0).tolist(),
                                     'rms':float(np.sqrt(np.mean(np.sum(e**2,axis=1))))}
    return ans


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);args=p.parse_args()
    root=args.root
    while not (root/'cal-fine-switch/log').exists() or 'Terminating on time limit' not in (root/'cal-fine-switch/log').read_text():
        time.sleep(5)
    selected,shared=templates(root)
    for d in DESIGNS:
        while len(list((root/d).glob('*/metrics.json')))<24:time.sleep(5)
        data=audit(root,d,selected,shared)
        (root/d/'tagged-comparison.json').write_text(json.dumps(data,indent=2)+'\n')
