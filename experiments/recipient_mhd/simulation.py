"""Run the pinned Athena++ problem and read its uniform Cartesian CT checkpoints."""
import os
from pathlib import Path
import subprocess

import numpy as np
from scipy.ndimage import map_coordinates

BOUNDS = ((-2., 2.), (-3., 3.), (0., 6.))
PILOT = (24, 36, 40)
FINE = (32, 48, 56)


def run(directory, shape=PILOT, bounds=BOUNDS, end=15., spacing=1., **options):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    blocks = {"job": {"problem_id": "ra"},
              "time": {"tlim": end, "nlim": -1, "cfl_number": .36,
                       "integrator": "vl2", "xorder": 2, "ncycle_out": 100},
              "hydro": {"gamma": 5/3}, "mesh": {},
              "problem": {"eta_ohm": .01, "spacing": spacing, **options}}
    for axis, (n, (lo, hi)) in enumerate(zip(shape, bounds), 1):
        blocks["mesh"].update({f"nx{axis}": n, f"x{axis}min": lo, f"x{axis}max": hi,
                               f"ix{axis}_bc": "user" if axis == 3 else "periodic",
                               f"ox{axis}_bc": "user" if axis == 3 else "periodic"})
    input_text = "".join(f"<{section}>\n" + "".join(f"{k} = {v}\n" for k,v in entries.items())
                         for section, entries in blocks.items())
    (directory/"input").write_text(input_text)
    with (directory/"log").open("w") as log:
        subprocess.run([os.environ["ATHENA_BIN"], "-i", "input"], cwd=directory,
                       stdout=log, stderr=subprocess.STDOUT, check=True)


def read(path, shape):
    nx, ny, nz = shape
    sizes = [(5,nz,ny,nx),(nz,ny,nx+1),(nz,ny+1,nx),(nz+1,ny,nx)]
    with open(path, "rb") as f:
        arrays = [np.fromfile(f,dtype="<f8",count=np.prod(s)).reshape(s) for s in sizes]
        assert not f.read(1)
    if not all(np.isfinite(a).all() for a in arrays) or np.min(arrays[0][0]) < 0.1:
        raise ValueError(f"invalid MHD state in {path}")
    return arrays


def write(path, arrays):
    with open(path,"wb") as f:
        for a in arrays:
            np.asarray(a, dtype="<f8", order="C").tofile(f)


def magnetic(arrays):
    _, bx, by, bz = arrays
    return np.stack(((bx[:,:,1:]+bx[:,:,:-1])/2, (by[:,1:]+by[:,:-1])/2,
                     (bz[1:]+bz[:-1])/2))


def spacing(shape, bounds=BOUNDS):
    return np.array([(b-a)/n for n,(a,b) in zip(shape,bounds)])


def axis_values(shape,bounds=BOUNDS):
    return [a+(np.arange(n)+.5)*(b-a)/n for n,(a,b) in zip(shape,bounds)]


def fieldline(arrays, shape, xy, z0=0., z1=6., step=.04):
    """RK4 field tracing with trilinear interpolation, periodic x/y and padded z centers."""
    b=magnetic(arrays)
    steps=int(np.ceil(abs(z1-z0)/step))
    h=(z1-z0)/steps
    xy=np.array(xy,dtype=float).copy()
    dx,dy,dz=spacing(shape)
    # Periodic ghost planes allow smooth interpolation precisely across a periodic seam.
    b=np.pad(b,((0,0),(0,0),(1,1),(1,1)),mode="wrap")
    def slope(q,z):
        indices=np.stack((np.full(len(q),np.clip(z/dz-.5,0,shape[2]-1)),
                          (q[:,1]+3)%6/dy+.5, (q[:,0]+2)%4/dx+.5))
        f=np.array([map_coordinates(a, indices,order=1,mode="nearest") for a in b])
        if np.min(f[2]) < .4: raise ValueError("guide field lost")
        return (f[:2]/f[2]).T
    for n in range(steps):
        z=z0+n*h
        k1=slope(xy,z)
        k2=slope(xy+h*k1/2,z+h/2)
        k3=slope(xy+h*k2/2,z+h/2)
        k4=slope(xy+h*k3,z+h)
        xy+=h*(k1+2*k2+2*k3+k4)/6
    return xy


def wrapped_y(y):
    return (np.asarray(y)+3)%6-3


def source_seeds():
    x,y=np.meshgrid(np.linspace(.23,.51,15),np.linspace(-.14,.14,15))
    return np.c_[x.ravel(),y.ravel()]


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("directory",type=Path)
    p.add_argument("--branch",choices=["switch","sham","off"],default="switch")
    p.add_argument("--fine",action="store_true");p.add_argument("--amplitude",type=float,default=0.)
    p.add_argument("--eta",type=float,default=.22)
    opts=p.parse_args()
    run(opts.directory, FINE if opts.fine else PILOT, amplitude=opts.amplitude,
        eta_peak=0 if opts.branch=="sham" else opts.eta, patch_y=-1.65 if opts.branch=="off" else 1.35)
