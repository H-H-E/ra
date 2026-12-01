// Single-block, Cartesian Athena++ problem for Ra's reconnection experiment.
// Arrays in the snapshot are doubles in k,j,i order, including all CT boundary faces.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include "../athena.hpp"
#include "../athena_arrays.hpp"
#include "../coordinates/coordinates.hpp"
#include "../eos/eos.hpp"
#include "../field/field.hpp"
#include "../field/field_diffusion/field_diffusion.hpp"
#include "../hydro/hydro.hpp"
#include "../mesh/mesh.hpp"
#include "../parameter_input.hpp"

namespace {
Real amplitude, sign_u, sign_v, eta_peak, patch_y, sheet_width, drag_rate;
int reversed, replay, frame;
Real output_spacing, diagnostic_cadence, plane_z;
bool sparse;
Real next_diag=0.;
const Real pi = 3.14159265358979323846;
Real sq(Real x) { return x*x; }
Real periodic(Real x, Real period) { return x-period*std::round(x/period); }
// Smooth compact support on [-1,1].
Real window(Real u) { return std::abs(u) < 1.0 ? sq(1-u*u) : 0.; }
Real shear(Real x) { return .8*std::tanh(std::sin(pi*x/2)/sheet_width); }

void diffusivity(FieldDiffusion *d, MeshBlock *m, const AthenaArray<Real>&,
                 const AthenaArray<Real>&, int il,int iu,int jl,int ju,int kl,int ku) {
  Real time=m->pmy_mesh->time;
  Real peak=(time>=3.5 && time<6.5 && !replay) ?
      eta_peak*sq(std::sin(pi*(time-3.5)/3)) : 0.;
  auto c=m->pcoord;
  for(int k=kl;k<=ku;++k) for(int j=jl;j<=ju;++j) {
    Real yz=peak*window((c->x3v(k)-2.)/1.15)*window(periodic(c->x2v(j)-patch_y,6.)/1.65);
    for(int i=il;i<=iu;++i)
      d->etaB(0,k,j,i)=yz*window(c->x1v(i)/1.0);
  }
}

template<bool lower>
void wall(MeshBlock*, Coordinates *c, AthenaArray<Real> &w, FaceField &b,
          Real t, Real, int il,int iu,int jl,int ju,int kl,int ku,int ng) {
  Real rate=0, center=0;
  if(lower && !replay && t>=0 && t<2.8) {
    int slot=t<1.4?0:1;
    bool first_twist=(slot==reversed);
    center=.375+(first_twist?-.15:.15);
    rate=amplitude*(first_twist?sign_u:-sign_v)*sq(std::sin(pi*(t-1.4*slot)/1.4));
  }
  for(int h=1;h<=ng;++h) {
    int g=lower?kl-h:ku+h, inside=lower?kl+h-1:ku-h+1;
    for(int j=jl;j<=ju;++j) for(int i=il;i<=iu;++i) {
      Real x=c->x1v(i)-center, y=periodic(c->x2v(j),6.);
      Real omega=rate*window(std::sqrt(x*x+y*y)/.59);
      w(IDN,g,j,i)=w(IDN,inside,j,i);
      w(IPR,g,j,i)=w(IPR,inside,j,i);
      w(IVX,g,j,i)=-2*omega*y-w(IVX,inside,j,i);
      w(IVY,g,j,i)= 2*omega*x-w(IVY,inside,j,i);
      w(IVZ,g,j,i)=-w(IVZ,inside,j,i);
    }
    for(int j=jl;j<=ju;++j) for(int i=il;i<=iu+1;++i)
      b.x1f(g,j,i)=b.x1f(inside,j,i);
    for(int j=jl;j<=ju+1;++j) for(int i=il;i<=iu;++i)
      b.x2f(g,j,i)=b.x2f(inside,j,i);
    // Extend normal field by discrete div B=0, leaving the physical CT face untouched.
    int face=lower?g:g+1, neighbor=lower?g+1:g;
    for(int j=jl;j<=ju;++j) for(int i=il;i<=iu;++i) {
      Real divt=(b.x1f(g,j,i+1)-b.x1f(g,j,i))/c->dx1f(i)
               +(b.x2f(g,j+1,i)-b.x2f(g,j,i))/c->dx2f(j);
      b.x3f(face,j,i)=b.x3f(neighbor,j,i)+(lower?1.:-1.)*c->dx3f(g)*divt;
    }
  }
}

void relax(MeshBlock *m,Real t,Real dt,const AthenaArray<Real>&,const AthenaArray<Real>&,
           const AthenaArray<Real>&,AthenaArray<Real>& u,AthenaArray<Real>&) {
  if(t<6.5 || replay || drag_rate==0) return;
  // Artificial drag for a specified post-switch relaxation regime. Remove kinetic energy.
  Real f=std::exp(-drag_rate*dt);
  for(int k=m->ks;k<=m->ke;++k) for(int j=m->js;j<=m->je;++j) for(int i=m->is;i<=m->ie;++i) {
    Real ke=(sq(u(IM1,k,j,i))+sq(u(IM2,k,j,i))+sq(u(IM3,k,j,i)))/(2*u(IDN,k,j,i));
    u(IEN,k,j,i)-=(1-f*f)*ke;
    for(int h=IM1;h<=IM3;++h) u(h,k,j,i)*=f;
  }
}

void state(MeshBlock *m,std::iostream& s,bool write) {
  auto row=[&](Real *ptr,int count) {
    if(write) s.write(reinterpret_cast<char*>(ptr),count*sizeof(Real));
    else s.read(reinterpret_cast<char*>(ptr),count*sizeof(Real));
  };
  int nx=m->ie-m->is+1;
  for(int h=0;h<NHYDRO;++h) for(int k=m->ks;k<=m->ke;++k) for(int j=m->js;j<=m->je;++j)
    row(&m->phydro->u(h,k,j,m->is),nx);
  FaceField &b=m->pfield->b;
  for(int k=m->ks;k<=m->ke;++k) for(int j=m->js;j<=m->je;++j) row(&b.x1f(k,j,m->is),nx+1);
  for(int k=m->ks;k<=m->ke;++k) for(int j=m->js;j<=m->je+1;++j) row(&b.x2f(k,j,m->is),nx);
  for(int k=m->ks;k<=m->ke+1;++k) for(int j=m->js;j<=m->je;++j) row(&b.x3f(k,j,m->is),nx);
  if(!s) throw std::runtime_error("incomplete binary state");
}
Real read_step(MeshBlock*) { return .01; }

void detector(Mesh *m, Real time) {
  MeshBlock *p=m->my_blocks(0);
  auto c=p->pcoord;
  int k=p->ks;
  while(k<p->ke-1 && c->x3v(k+1)<plane_z) ++k;
  Real frac=(plane_z-c->x3v(k))/c->dx3f(k);
  Real bound=0.;
  auto &u=p->phydro->u; auto &b=p->pfield->b;
  for(int iz=p->ks;iz<=p->ke;++iz) for(int jy=p->js;jy<=p->je;++jy) for(int ix=p->is;ix<=p->ie;++ix) {
    Real rho=u(IDN,iz,jy,ix);
    Real v2=(sq(u(IM1,iz,jy,ix))+sq(u(IM2,iz,jy,ix))+sq(u(IM3,iz,jy,ix)))/sq(rho);
    Real b2=.25*(sq(b.x1f(iz,jy,ix)+b.x1f(iz,jy,ix+1))+sq(b.x2f(iz,jy,ix)+b.x2f(iz,jy+1,ix))
                +sq(b.x3f(iz,jy,ix)+b.x3f(iz+1,jy,ix)));
    Real pressure=(p->peos->GetGamma()-1)*(u(IEN,iz,jy,ix)-.5*(rho*v2+b2));
    if(!(rho>0. && pressure>0.)) throw std::runtime_error("unphysical replay state");
    bound=std::max(bound,std::sqrt(v2)+std::sqrt((p->peos->GetGamma()*pressure+b2)/rho));
  }
  std::ofstream("speed.tsv",std::ios::app)<<std::setprecision(12)<<time<<" "<<bound<<"\n";
  std::ofstream f("plane.bin",std::ios::binary|std::ios::app);
  f.write(reinterpret_cast<char*>(&time),sizeof(Real));
  for(int v=0;v<8;++v) for(int j=p->js;j<=p->je;++j) for(int i=p->is;i<=p->ie;++i) {
    Real sample=0.;
    for(int h=0;h<2;++h) {
      int z=k+h;
      auto &u=p->phydro->u;
      auto &b=p->pfield->b;
      Real value;
      if(v==0 || v==4) value=u(v,z,j,i);
      else if(v<=3) value=u(v,z,j,i)/u(IDN,z,j,i);
      else if(v==5) value=(b.x1f(z,j,i)+b.x1f(z,j,i+1))/2;
      else if(v==6) value=(b.x2f(z,j,i)+b.x2f(z,j+1,i))/2;
      else value=(b.x3f(z,j,i)+b.x3f(z+1,j,i))/2;
      sample+=(h?frac:1-frac)*value;
    }
    f.write(reinterpret_cast<char*>(&sample),sizeof(Real));
  }
}

void budgets(Mesh *m, Real t) {
  auto p=m->my_blocks(0); auto c=p->pcoord; auto &u=p->phydro->u;
  auto &b=p->pfield->b; auto &flux=p->phydro->flux[X3DIR];
  Real injected=0., heat=0., kinetic=0., b2sum=0.;
  for(int j=p->js;j<=p->je;++j) for(int i=p->is;i<=p->ie;++i)
    injected+=flux(IEN,p->ks,j,i)*c->dx1f(i)*c->dx2f(j);
  for(int k=p->ks;k<=p->ke;++k) for(int j=p->js;j<=p->je;++j) for(int i=p->is;i<=p->ie;++i) {
    Real dv=c->dx1f(i)*c->dx2f(j)*c->dx3f(k);
    Real x=c->x1v(i), y=c->x2v(j), z=c->x3v(k);
    if(t>3.5 && t<6.5 && std::abs(z-2)<1.15 && std::abs(x)<1) {
      auto &cc=p->pfield->bcc;
      int iz=k,jy=j,ix=i;
      auto gradient=[&](int comp,int axis) {
        int zk=(axis==2), yj=(axis==1), xi=(axis==0);
        Real d=(axis==2?c->dx3f(iz):(axis==1?c->dx2f(jy):c->dx1f(ix)));
        return (cc(comp,iz+zk,jy+yj,ix+xi)-cc(comp,iz-zk,jy-yj,ix-xi))/(2*d);
      };
      Real jsq=sq(gradient(2,1)-gradient(1,2))+sq(gradient(0,2)-gradient(2,0))
              +sq(gradient(1,0)-gradient(0,1));
      Real eta=eta_peak*sq(std::sin(pi*(t-3.5)/3))*window(x)*window((z-2)/1.15)
               *window(periodic(y-patch_y,6.)/1.65);
      heat+=dv*eta*jsq;
    }
    if(std::abs(x-.20)<.4 && std::abs(y-2.15)<.55 && std::abs(z-4.4)<.55) {
      kinetic+=dv*(sq(u(IM1,k,j,i))+sq(u(IM2,k,j,i))+sq(u(IM3,k,j,i)))/u(IDN,k,j,i);
      b2sum+=dv*(sq((b.x1f(k,j,i)+b.x1f(k,j,i+1))/2)+sq((b.x2f(k,j,i)+b.x2f(k,j+1,i))/2)
                +sq((b.x3f(k,j,i)+b.x3f(k+1,j,i))/2));

    }
  }
  std::ofstream("budget.tsv",std::ios::app)<<std::setprecision(12)<<t<<" "<<injected<<" "<<heat<<" "<<kinetic/b2sum<<"\n";
}

void dump(Mesh *m,int serial, Real timestamp) {
  std::ostringstream name; name<<"frame"<<std::setw(3)<<std::setfill('0')<<serial<<".bin";
  std::fstream out(name.str(),std::ios::binary|std::ios::out);
  state(m->my_blocks(0),out,true);
  std::ofstream("times.tsv",std::ios::app)<<serial<<"\t"<<std::setprecision(15)<<timestamp<<"\n";
}
}

void Mesh::InitUserMeshData(ParameterInput *p) {
  auto val=[&](const char *name,Real def){return p->GetOrAddReal("problem",name,def);};
  amplitude=val("amplitude",1.1); sign_u=val("sign_u",1); sign_v=val("sign_v",1);
  reversed=val("reversed",0); eta_peak=val("eta_peak",.22); patch_y=val("patch_y",1.35);
  sheet_width=val("sheet_width",.24); drag_rate=val("drag_rate",1.2);
  replay=val("replay",0); output_spacing=val("spacing",1.); frame=0;
  sparse=val("sparse",1); diagnostic_cadence=val("diagnostic_cadence",.08); plane_z=val("plane_z",4.65);
  if(replay) EnrollUserTimeStepFunction(read_step);
  EnrollUserBoundaryFunction(BoundaryFace::inner_x3,wall<true>);
  EnrollUserBoundaryFunction(BoundaryFace::outer_x3,wall<false>);
  EnrollFieldDiffusivity(diffusivity); EnrollUserExplicitSourceFunction(relax);
}

void MeshBlock::ProblemGenerator(ParameterInput*) {
  if(replay) {
    std::fstream input("seed.bin",std::ios::binary|std::ios::in);
    state(this,input,false); return;
  }
  auto &b=pfield->b;
  for(int k=ks;k<=ke;++k) for(int j=js;j<=je;++j) for(int i=is;i<=ie+1;++i) b.x1f(k,j,i)=0.;
  for(int k=ks;k<=ke;++k) for(int j=js;j<=je+1;++j) for(int i=is;i<=ie;++i) b.x2f(k,j,i)=shear(pcoord->x1v(i));
  for(int k=ks;k<=ke+1;++k) for(int j=js;j<=je;++j) for(int i=is;i<=ie;++i) b.x3f(k,j,i)=1.;
  for(int k=ks;k<=ke;++k) for(int j=js;j<=je;++j) for(int i=is;i<=ie;++i) {
    Real by=b.x2f(k,j,i);
    phydro->u(IDN,k,j,i)=1.;
    for(int h=IM1;h<=IM3;++h) phydro->u(h,k,j,i)=0.;
    phydro->u(IEN,k,j,i)=(.65-.5*by*by)/(peos->GetGamma()-1)+.5*(1+by*by);
  }
}

void Mesh::UserWorkInLoop() {
  // The conserved state has advanced; Athena increments mesh time after this hook.
  Real now=time+dt;
  if(replay) { detector(this,now); return; }
  if(now>=next_diag) { budgets(this,now); next_diag+=diagnostic_cadence; }
  if(now+1e-10 >= (frame+1)*output_spacing) {
    ++frame;
    Real target=frame*output_spacing;
    if(!sparse || std::abs(target-3.25)<.01 || target>=13.99) dump(this,frame,now);
  }
}
void Mesh::UserWorkAfterLoop(ParameterInput*) { if(!replay) dump(this,999,time); }
