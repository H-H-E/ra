"""Isolated upper-slab replay, divergence-preserving packet injection, and local flux."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from simulation import BOUNDS, axis_values, magnetic, read, run, spacing, write


def crop_z(arrays, shape, start):
    dz=spacing(shape)[2]
    k=int(np.ceil(start/dz-1e-10))
    return ([arrays[0][:,k:].copy(),*(v[k:].copy() for v in arrays[1:])],
            (shape[0],shape[1],shape[2]-k), (*BOUNDS[:2],(k*dz,6.)))


def fast_bound(arrays):
    u=arrays[0]
    b=magnetic(arrays)
    rho=u[0]
    v2=np.sum((u[1:4]/rho)**2,axis=0)
    b2=np.sum(b*b,axis=0)
    p=(5/3-1)*(u[4]-.5*rho*v2-.5*b2)
    assert rho.min()>0 and p.min()>0
    return float((np.sqrt(v2)+np.sqrt(((5/3)*p+b2)/rho)).max())


def add_tilt(arrays, tilt):
    old=magnetic(arrays)[0]
    arrays[1]+=tilt
    arrays[0][4]+=.5*((old+tilt)**2-old**2)


def add_packet(arrays, shape, bounds, strength, center=(.20,1.93), widths=(.48,.48)):
    # Discrete curl of a smooth compact A_z on mesh edges. Stokes' theorem preserves div B.
    dx,dy,dz=spacing(shape,bounds)
    nx,ny,nz=shape
    x=np.linspace(-2,2,nx+1); y=np.linspace(-3,3,ny+1)
    z=axis_values(shape,bounds)[2]
    r2=((x[None,:]-center[0])/widths[0])**2+((y[:,None]-center[1])/widths[1])**2
    az=strength*np.maximum(1-r2,0)[None,:,:]**3 * np.maximum(1-((z-4.13)/.30)**2,0)[:,None,None]**3
    bx=np.diff(az,axis=1)/dy
    by=-np.diff(az,axis=2)/dx
    delta=np.stack(((bx[:,:,1:]+bx[:,:,:-1])/2,(by[:,1:]+by[:,:-1])/2,np.zeros((nz,ny,nx))))
    b=magnetic(arrays);u=arrays[0]; rho=u[0]
    dm=-np.sqrt(rho)*delta
    u[4]+=np.sum((u[1:4]+.5*dm)*dm/rho+(b+.5*delta)*delta,axis=0)
    u[1:4]+=dm
    arrays[1]+=bx;arrays[2]+=by
    return float(np.sum(delta*delta)*dx*dy*dz)


def local_run(arrays,shape,bounds,folder):
    folder.mkdir()
    write(folder/'seed.bin',arrays)
    run(folder,shape,bounds,end=.7,replay=1,eta_ohm=0)
    raw=np.fromfile(folder/'plane.bin',dtype='<f8').reshape(-1,1+8*shape[0]*shape[1])
    assert np.isfinite(raw).all()
    bound=float(np.loadtxt(folder/"speed.tsv")[:,1].max())
    return raw[:,0].copy(),raw[:,1:].reshape(-1,8,shape[1],shape[0]).copy(),bound


def score(base,shape,scratch,cut=3.15,strength=.001,tilt=0.,
          center=(.20,1.93),widths=(.48,.48),detector=(.20,2.15)):
    isolated,local_shape,bounds=crop_z(base,shape,cut)
    if tilt:add_tilt(isolated,tilt)
    vmax=fast_bound(isolated)
    with TemporaryDirectory(dir=scratch) as working:
        root=Path(working)
        times,reference,speed0=local_run(isolated,local_shape,bounds,root/'reference')
        energy=add_packet(isolated,local_shape,bounds,strength,center,widths)
        probe_times,packet,speed1=local_run(isolated,local_shape,bounds,root/'packet')
    vmax=max(vmax,speed0,speed1)
    if not np.allclose(times,probe_times,atol=1e-10) or abs(times[-1]-.7)>1e-8:
        raise ValueError("unsynchronized replay times")
    rho=reference[:,0]
    b=reference[:,5:8]; unit=b/np.linalg.norm(b,axis=1)[:,None]
    dv=packet[:,1:4]-reference[:,1:4];db=packet[:,5:8]-b
    outgoing=dv-db/np.sqrt(rho)[:,None]
    perp=outgoing-unit*np.sum(unit*outgoing,axis=1)[:,None]
    flux=.25*np.sqrt(rho)*b[:,2]*np.sum(perp*perp,axis=1)
    x,y,_=axis_values(local_shape,bounds);dx,dy,_=spacing(local_shape,bounds)
    # Left/right fractions for a pixel crossed by the detector split.
    split=np.clip(2*(x-detector[0])/dx,-1,1)
    aperture=(abs(x[None,:]-detector[0])<.75)&(abs(y[:,None]-detector[1])<.85)
    valid=(times>=.28-1e-9)&(times<=.70+1e-9)
    def integrate(weights):
        density=(flux*weights).sum(axis=(1,2))*dx*dy
        return float(np.trapezoid(density[valid],times[valid])/energy)
    return {"score":integrate(aperture*split),"captured":integrate(aperture),
            "input_energy":energy,"max_speed_bound":vmax,
            "boundary_time":min(4.65-bounds[2][0],6.-4.65)/vmax}
