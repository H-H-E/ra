"""Energy registration on three-dimensional no-write maps with periodic field tracing."""
import argparse
import ctypes
from functools import lru_cache
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from simulation import axis_values, fieldline, magnetic, read, wrapped_y

GRIDS = {"base":(24,36,40), "fine":(32,48,56), "refined":(48,60,64), "finest":(64,72,80)}
BUILD = tempfile.TemporaryDirectory()


@lru_cache
def kernels():
    libpath = Path(BUILD.name)/"kernels.so"
    subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC",str(HERE/"kernels.cpp"),
                    "-o",str(libpath)], check=True)
    lib=ctypes.CDLL(str(libpath))
    vec=np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    integer=ctypes.c_int
    real=ctypes.c_double
    lib.trace.argtypes=[vec,integer,integer,integer,vec,integer,real,real,real]
    lib.score_packets.argtypes=[vec,integer,integer,integer,vec,vec,integer,vec]
    lib.trace.restype=lib.score_packets.restype=None
    return lib


def trace(field, points, z0, z1, step):
    out=np.array(points,dtype=float,order="C",copy=True)
    kernels().trace(field,*field.shape[:0:-1],out,len(out),z0,z1,step)
    if not np.isfinite(out).all():
        raise ValueError("nonfinite field line or guide field below 0.4")
    return out


def receiver(points):
    return (abs(points[:,0]-.25)<.28)&(abs(wrapped_y(points[:,1]-2.8))<.55)


def cell_map(pre,post,shape,z,n,step):
    nx,ny,_=shape
    x=-2+(np.arange(nx*n)+.5)*4/(nx*n)
    y=-3+(np.arange(ny*n)+.5)*6/(ny*n)
    # Translation symmetry holds only for the unforced pre-switch state.
    start=np.column_stack((x,np.zeros_like(x)))
    bot=trace(pre,start,z,0.,step)
    top=trace(pre,start,z,6.,step)
    old=(np.minimum((bot[:,0]-.225)**2,(bot[:,0]-.525)**2)[None,:]
         +wrapped_y(y[:,None]+bot[:,1])**2<.59**2)
    in_receiver=(abs(top[:,0]-.25)<.28)[None,:] & (abs(wrapped_y(y[:,None]+top[:,1]-2.8))<.55)
    j,i=np.nonzero(in_receiver & ~old)
    p=np.column_stack((x[i],y[j]))
    lower=trace(post,p,z,0.,step)
    core=(abs(lower[:,0]-.37)<=.14)&(abs(wrapped_y(lower[:,1]))<=.14)
    new=np.zeros_like(old)
    new[j[core],i[core]]=receiver(trace(post,p[core],z,6.,step))
    return np.stack([v.reshape(ny,n,nx,n).mean(axis=(1,3)) for v in (new,old)])


def build(root,oldroot,grid,n,step):
    shape=GRIDS[grid]
    folder=(oldroot/("cal-"+grid+"-switch")) if grid in ("base","fine") else root/grid
    pre=magnetic(read(folder/"frame013.bin",shape))
    final=read(folder/"frame999.bin",shape)
    post=magnetic(final)
    if np.max(np.ptp(pre,axis=2))>1e-12:
        raise ValueError("pre-switch state varies with y")
    # Independent Python RK4 implementation checks interpolation, seams and direction.
    p=np.random.default_rng(7194).uniform((-1.99,-2.99),(1.99,2.99),(32,2))
    for z1 in (0.,6.):
        ref=fieldline(final,shape,p,4.13,z1,step)
        np.testing.assert_allclose(trace(post,p,4.13,z1,step),ref,rtol=0,atol=2e-10)
    z=axis_values(shape)[2]
    heights=np.r_[4.13,z[abs(z-4.13)<.30]]
    maps=np.array([cell_map(pre,post,shape,h,n,step) for h in heights])
    filename=root/f"{grid}-q{n}-step{step:g}.npz"
    np.savez_compressed(filename,heights=heights,maps=maps)
    print(grid,n,step,"peak strict fraction",maps[:,0].max(),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path);parser.add_argument("oldroot",type=Path)
    parser.add_argument("grid",choices=GRIDS);parser.add_argument("n",type=int)
    parser.add_argument("--step",type=float,default=.04)
    a=parser.parse_args()
    build(a.root,a.oldroot,a.grid,a.n,a.step)
