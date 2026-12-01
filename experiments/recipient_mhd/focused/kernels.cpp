// Numerical kernels for strictly tagged subcell quadrature and compact-packet energies.
#include <algorithm>
#include <cmath>
#include <limits>

namespace {
struct Pair { double x,y; };
struct Field {
  const double* b;
  int nx,ny,nz;
  Pair slope(double x,double y,double z) const {
    double u=(x+2)*nx/4.-.5, v=(y+3)*ny/6.-.5;
    double w=std::clamp(z*nz/6.-.5,0.,double(nz-1));
    int i=std::floor(u),j=std::floor(v),k=std::floor(w);
    u-=i; v-=j; w-=k;
    i=(i%nx+nx)%nx; j=(j%ny+ny)%ny;
    int ip=(i+1)%nx,jp=(j+1)%ny,kp=std::min(k+1,nz-1);
    double vals[3];
    for(int c=0;c<3;++c) {
      const double* a=b+c*nz*ny*nx;
      auto layer=[&](int iz){
        const double* p=a+iz*ny*nx;
        double l=p[j*nx+i]+u*(p[j*nx+ip]-p[j*nx+i]);
        double r=p[jp*nx+i]+u*(p[jp*nx+ip]-p[jp*nx+i]);
        return l+v*(r-l);
      };
      double lo=layer(k);
      vals[c]=lo+w*(layer(kp)-lo);
    }
    if(vals[2]<.4) return {NAN,NAN};
    return {vals[0]/vals[2],vals[1]/vals[2]};
  }
};
}

extern "C" void trace(const double* b, int nx,int ny,int nz, double* xy,int count,
                      double z0,double z1,double maxstep) {
  const Field field{b,nx,ny,nz};
  int steps=std::max(1,int(std::ceil(std::abs(z1-z0)/maxstep)));
  double h=(z1-z0)/steps;
  for(int p=0;p<count;++p) {
    double x=xy[2*p],y=xy[2*p+1];
    for(int s=0;s<steps;++s) {
      double z=z0+s*h;
      auto a=field.slope(x,y,z);
      auto b1=field.slope(x+.5*h*a.x,y+.5*h*a.y,z+.5*h);
      auto c=field.slope(x+.5*h*b1.x,y+.5*h*b1.y,z+.5*h);
      auto d=field.slope(x+h*c.x,y+h*c.y,z+h);
      x+=h/6*(a.x+2*b1.x+2*c.x+d.x);
      y+=h/6*(a.y+2*b1.y+2*c.y+d.y);
    }
    xy[2*p]=x;xy[2*p+1]=y;
  }
}

// maps[z, channel, y, x] stores strictly new and originally driven area fractions.
// configs[row] contains center x,y, minor/major radii and rotation in radians.
extern "C" void score_packets(const double* maps,int nx,int ny,int layers,
                              const double* heights,const double* configs,int count,
                              double* result) {
  double dx=4./nx,dy=6./ny;
  for(int p=0;p<count;++p) {
    const double* cfg=configs+5*p; double cs=std::cos(cfg[4]),sn=std::sin(cfg[4]);
    double ex=std::hypot(cfg[2]*cs,cfg[3]*sn),ey=std::hypot(cfg[2]*sn,cfg[3]*cs);
    double total=0,tag=0,old=0,maxweight=0;
    for(int k=0;k<layers;++k) {
      double z=heights[k],xc=cfg[0],yc=cfg[1]+.6*(z-4.13);
      double wz=std::pow(std::max(0.,1-std::pow((z-4.13)/.30,2)),6);
      int imin=std::floor((xc-ex+2)/dx)-1,imax=std::ceil((xc+ex+2)/dx)+1;
      int jmin=std::floor((yc-ey+3)/dy)-1,jmax=std::ceil((yc+ey+3)/dy)+1;
      auto potential=[&](int i,int j){
        double x=-2+i*dx-xc,y=-3+j*dy-yc;
        double u=(x*cs+y*sn)/cfg[2],v=(-x*sn+y*cs)/cfg[3];
        double f=std::max(0.,1-u*u-v*v);
        return f*f*f;
      };
      for(int j=jmin;j<jmax;++j) {
        double a=potential(imin,j),c=potential(imin,j+1);
        for(int i=imin;i<imax;++i) {
          double b=potential(i+1,j),d=potential(i+1,j+1);
          double bx=(c+d-a-b)/ (2*dy),by=(a+c-b-d)/(2*dx);
          double w=(bx*bx+by*by)*wz;
          int idx=((j%ny+ny)%ny)*nx+(i%nx+nx)%nx;
          total+=w;tag+=w*maps[(2*k)*ny*nx+idx];old+=w*maps[(2*k+1)*ny*nx+idx];
          maxweight=std::max(maxweight,w);
          a=b;c=d;
        }
      }
    }
    result[3*p]=tag/total;result[3*p+1]=old/total;result[3*p+2]=maxweight/total;
  }
}
