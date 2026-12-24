/* test_coll.cu : tests of the GPU collision kernels (gpucoll2.cu).
   No MPI, no files.  Built with nvcc (test-coll) or the CPU emulation
   (test-coll-emu); same checks in double and single precision.
   Units: v in v_te, time in 1/omega_pe, lengths in lambda_De.          */
#include "../cuda/gpu_compat.h"
#include <vector>
#include <random>
#include <set>
extern "C" {
void gpu_init(int, int *, int *, int *);
void gpu_setgbsize(int);
int gpu_is_emulated();
void gpu_malloc(void **, long, int *);
void gpu_free(void *);
void cgpucellsort2l(real_t *, int *, int *, int *, int, int, int, int, int, int, int, real_t, real_t);
void cgpucollsame2l(real_t *, int *, int *, double, real_t, int, int, int, int, int, int, int);
void cgpucollinter2l(real_t *, real_t *, int *, int *, int *, int *, double, real_t, real_t, real_t, real_t, int, int, int, int, int, int, int, int);
void cgpucollfix2l(real_t *, int *, real_t *, double, int, int, int, int, int, int);
}
static const int MX = 16, NT = 4, MX1 = 2, NC = 256, NOFF = 32;
static const double PI = 3.14159265358979;
static int nfail = 0;
static void check(const char *s, double v, double ref, double tol) {
   bool ok = fabs(v - ref) <= tol;
   if (!ok) nfail++;
   printf("%s %-58s %12.5e  expected %12.5e +- %8.1e\n",ok ? " PASS " : "*FAIL*",s,v,ref,tol);
}
struct species {
   int npt, nm;                       /* particles per tile, array size */
   std::vector<real_t> h;
   real_t *g; int *kp, *idx, *cst;
   std::vector<int> khost;
   template <class F> species(int ppc, unsigned seed, F vel, bool lumpy = false) {
      std::mt19937_64 r(seed);
      std::uniform_real_distribution<double> u(0.,1.);
      npt = ppc*NC; nm = npt + npt/4 + 10;
      h.assign((size_t) 5*nm*NT,0);
      for (int k = 0; k < NT; k++) for (int j = 0; j < npt; j++) {
         double x = u(r)*MX, y = u(r)*MX, v[3];
         if (!lumpy) { x = j % MX + u(r)*.999; y = (j/MX) % MX + u(r)*.999; }
         vel(r,v);
         size_t o = j + (size_t) 5*nm*k;
         h[o] = x + MX*(k % MX1); h[o+nm] = y + MX*(k/MX1) + NOFF;
         for (int i = 0; i < 3; i++) h[o+(2+i)*nm] = v[i];
      }
      int irc = 0;
      gpu_malloc((void **) &g,h.size()*sizeof(real_t),&irc);
      gpu_malloc((void **) &kp,NT*sizeof(int),&irc);
      gpu_malloc((void **) &idx,(long) nm*NT*sizeof(int),&irc);
      gpu_malloc((void **) &cst,(NC+1)*NT*sizeof(int),&irc);
      khost.assign(NT,npt);
      gpu_memcpy_h2d(g,h.data(),h.size()*sizeof(real_t));
      gpu_memcpy_h2d(kp,khost.data(),NT*sizeof(int));
   }
   ~species() { gpu_free(g); gpu_free(kp); gpu_free(idx); gpu_free(cst); }
   void sort() { cgpucellsort2l(g,kp,idx,cst,NOFF,5,nm,MX,MX,MX1,NT,1.,1.); }
   void get() { gpu_memcpy_d2h(h.data(),g,h.size()*sizeof(real_t)); }
   double v(int k, int j, int i) { return h[j + (size_t) nm*(2+i+5*k)]; }
/* s[0..2] mean u, s[3..5] mean u_i^2, s[6] mean kinetic energy/m        */
   void sums(double s[7], bool rel) {
      get();
      for (int i = 0; i < 7; i++) s[i] = 0.;
      for (int k = 0; k < NT; k++) for (int j = 0; j < npt; j++) {
         double u2 = 0.;
         for (int i = 0; i < 3; i++) { double w = v(k,j,i); s[i] += w; s[3+i] += w*w; u2 += w*w; }
         s[6] += rel ? u2/(1. + sqrt(1. + u2)) : .5*u2;
      }
      for (int i = 0; i < 7; i++) s[i] /= (double) npt*NT;
   }
};
static std::normal_distribution<double> gauss(0.,1.);

int main() {
   int nd, id, irc = 0;
   double a[7], b[7], c[7], d[7];
   gpu_init(0,&nd,&id,&irc);
   if (irc) return 1;
   gpu_setgbsize(gpu_is_emulated() ? 8 : 128);
   const double eps = sizeof(real_t) == 8 ? 1.e-12 : 2.e-5;
   const double C0 = 6.6/(4*PI*410.83);           /* the 1 keV, 1e21 case */
   auto maxw = [](double t1, double t2, double t3) {
      return [=](std::mt19937_64 &r, double *v) {
         v[0] = sqrt(t1)*gauss(r); v[1] = sqrt(t2)*gauss(r); v[2] = sqrt(t3)*gauss(r); }; };

/* 1. cell lists of a random, uneven load */
   { species e(20,1,maxw(1,1,1),true);
     e.sort();
     std::vector<int> ix((size_t) e.nm*NT), cs((NC+1)*NT);
     gpu_memcpy_d2h(ix.data(),e.idx,ix.size()*sizeof(int));
     gpu_memcpy_d2h(cs.data(),e.cst,cs.size()*sizeof(int));
     long bad = 0;
     for (int k = 0; k < NT; k++) {
        std::set<int> seen;
        if (cs[(NC+1)*k] != 0 || cs[NC+(NC+1)*k] != e.npt) bad++;
        for (int l = 0; l < NC; l++) for (int i = cs[l+(NC+1)*k]; i < cs[l+1+(NC+1)*k]; i++) {
           int j = ix[i+(size_t) e.nm*k];
           size_t o = j + (size_t) 5*e.nm*k;
           int q = (int) floor(e.h[o]) - MX*(k%MX1) + MX*((int) floor(e.h[o+e.nm]) - NOFF - MX*(k/MX1));
           if (q != l || !seen.insert(j).second) bad++;
        }
        if ((int) seen.size() != e.npt) bad++;
     }
     check("cell lists: wrong, missing or repeated particles",bad,0.,0.);
   }
/* 2. e-e: conservation and relaxation of T_x = 1.2, T_perp = 0.9 (NRL)   */
   { int ppc = 255; species e(ppc,2,maxw(1.2,.9,.9)); double dt = 2.;
     e.sums(a,false);
     double p = a[3]*0+1.2, q = .9, r0 = a[3] - .5*(a[4]+a[5]), lam = 0.;
     for (int n = 0; n < 300; n++) { e.sort();
        cgpucollsame2l(e.g,e.idx,e.cst,C0*dt/ppc,1.,5,e.nm,NC,NT,0,n,1); }
     e.sums(b,false);
     for (int n = 0; n < 60000; n++) { double A = q/p - 1., x = sqrt(-A);
        double nu = 2.*sqrt(PI)*C0/(4*PI)/pow(p,1.5)/(A*A)*(-3. + (A+3.)*atanh(x)/x);
        double f = nu*(q-p)*.01; q -= f; p += 2*f; }
     lam = (p-q)/.3;
     check("e-e: energy after/before",b[6]/a[6],1.,30*eps);
     check("e-e: change of <v_x>",b[0]-a[0],0.,30*eps);
     check("e-e: anisotropy left at t = 600 (NRL)",(b[3]-.5*(b[4]+b[5]))/r0,lam,.03);
   }
/* 3. fixed ions: a beam keeps |u| and decays as exp(-s t), s known        */
   for (int rel = 0; rel < 2; rel++) {
     double u0 = rel ? 2. : 1.;
     species e(100,3,[=](std::mt19937_64 &, double *v) { v[0] = u0; v[1] = v[2] = 0.; });
     std::vector<real_t> one(NT,1); real_t *dni;
     gpu_malloc((void **) &dni,NT*sizeof(real_t),&irc);
     gpu_memcpy_h2d(dni,one.data(),NT*sizeof(real_t));
     double cs = rel ? .05 : 13*C0*.2, rate = cs/(u0*u0*u0)*(rel ? sqrt(1+u0*u0) : 1.);
     int ns = 200;
     for (int n = 0; n < ns; n++) cgpucollfix2l(e.g,e.kp,dni,cs,5,e.nm,NT,rel,n,2);
     e.sums(b,rel);
     check(rel ? "fixed ions, relativistic: <u_x>/u0" : "fixed ions: <v_x>/v0",b[0]/u0,exp(-rate*ns),.006);
     check("            <u^2>/u0^2",(b[3]+b[4]+b[5])/(u0*u0),1.,ns*eps);
     gpu_free(dni);
   }
/* 4a. e-i, one step on heavy ions at rest: the ion heating has a closed    */
/*     form, sum of mu**2 g**2 (1 - exp(-s))/mi over the electrons          */
   for (int iz = 1; iz <= 4; iz += 3) for (int rel = 0; rel < 2; rel++) {
     double mi = 1.e4, mu = mi/(1. + mi), Z = iz, vt = rel ? .02 : 1., m1 = 0., ex = 0.;
     double x = 1.e-3*vt*vt*vt; int ppc = 512;
     for (int q = 0; q < 4; q++) {
        species e(ppc,40+q,maxw(vt*vt,vt*vt,vt*vt)), i(ppc,50+q,maxw(0,0,0));
        e.sort(); i.sort();
        for (int k = 0; k < NT; k++) for (int j = 0; j < e.npt; j++) {
           double g2 = pow(e.v(k,j,0),2) + pow(e.v(k,j,1),2) + pow(e.v(k,j,2),2);
           ex += mu*mu*g2*(1. - exp(-x/(mu*mu*g2*sqrt(g2))))/(e.npt*NT); }
        cgpucollinter2l(e.g,i.g,e.idx,i.idx,e.cst,i.cst,x/ppc,1.,mi,1.,1./Z,5,e.nm,i.nm,NC,NT,rel,q,3);
        i.sums(b,rel); m1 += b[6]*mi*mi; }
     char s[80];
     sprintf(s,"e-i, Z = %d%s: ion heating in one step",iz,rel ? ", relativistic" : "");
     check(s,m1/ex,1.,.01);
   }
/* 4b. temperature exchange, mi = 20, T_i = 0.25 at the start.  Reference:  */
/*     Fokker-Planck solution for f_e(v,t).  The NRL formula (0.135, 0.344) */
/*     assumes Maxwellian electrons and is 12-18 % higher.                  */
   for (int iz = 1; iz <= 4; iz += 3) for (int rel = 0; rel < 2; rel++) {
     double mi = 20., Z = iz, vt = rel ? .02 : 1., v2 = vt*vt, x = 10.*vt*v2;
     int ppc = 128, ns = 1600; double dt = (iz == 1 ? .375 : .075);
     species e(ppc,4,maxw(v2,v2,v2)), i(ppc,5,maxw(v2*.25/mi,v2*.25/mi,v2*.25/mi));
     e.sums(a,rel); i.sums(b,rel);
     for (int n = 0; n < ns; n++) { e.sort(); i.sort();
        cgpucollsame2l(e.g,e.idx,e.cst,C0*x*dt/ppc,1.,5,e.nm,NC,NT,rel,n,1);
        cgpucollinter2l(e.g,i.g,e.idx,i.idx,e.cst,i.cst,C0*x*Z*Z*dt/ppc,1.,mi,1.,1./Z,5,e.nm,i.nm,NC,NT,rel,n,3); }
     e.sums(c,rel); i.sums(d,rel);
     char s[80];
     sprintf(s,"e-i, Z = %d%s: rise of T_i",iz,rel ? ", relativistic" : "");
     double ref = iz == 1 ? .1201 : .2833;
     check(s,(d[6]-b[6])*mi/1.5/v2,ref,.05*ref);
     check("            total energy after/before",(c[6]+d[6]*mi/Z)/(a[6]+b[6]*mi/Z),1.,iz == 1 ? 200*eps : .02);
     check("            change of momentum / (m v_te)",(c[0]-a[0] + (d[0]-b[0])*mi/Z)/vt,0.,iz == 1 ? 200*eps : .02);
   }
/* 5. relativistic e-e at 200 keV: conservation; unequal counts per cell   */
   { species e(63,6,maxw(.8,.2,.2),true), i(17,7,maxw(.01,.01,.01),true);
     e.sums(a,true); i.sums(b,true);
     for (int n = 0; n < 100; n++) { e.sort(); i.sort();
        cgpucollsame2l(e.g,e.idx,e.cst,.02/63,1.,5,e.nm,NC,NT,1,n,1);
        cgpucollinter2l(e.g,i.g,e.idx,i.idx,e.cst,i.cst,.02/63,1.,4.,1.,1.,5,e.nm,i.nm,NC,NT,1,n,3); }
     e.sums(c,true); i.sums(d,true);
     double f = 17./63.;
     check("hot, uneven e and i, relativistic: energy",(c[6]+4*f*d[6])/(a[6]+4*f*b[6]),1.,100*eps);
     check("            change of momentum",(c[0]-a[0]) + 4*f*(d[0]-b[0]),0.,100*eps);
     check("            anisotropy decreases",c[3]/c[4] < .7*a[3]/a[4],1.,0.);
   }
/* 6. T_e = T_i stays so with unequal weights (Z = 13, 1836*27)            */
   { double mi = 1836.2*27, Z = 13.; int ppc = 64; double dt = .1;
     species e(ppc,8,maxw(1,1,1)), i(ppc,9,maxw(1/mi,1/mi,1/mi));
     e.sums(a,false); i.sums(b,false);
     for (int n = 0; n < 500; n++) { e.sort(); i.sort();
        cgpucollinter2l(e.g,i.g,e.idx,i.idx,e.cst,i.cst,C0*Z*Z*dt/ppc,1.,mi,1.,1./Z,5,e.nm,i.nm,NC,NT,0,n,3); 
        cgpucollsame2l(i.g,i.idx,i.cst,C0*Z*Z*Z*dt/ppc,mi,5,i.nm,NC,NT,0,n,4); }
     e.sums(c,false); i.sums(d,false);
     check("Z = 13 equilibrium: T_e after/before",c[6]/a[6],1.,.004);
     check("            T_i after/before",d[6]/b[6],1.,.02);
   }
   printf(nfail ? "%d test(s) FAILED\n" : "all collision tests passed\n",nfail);
   return nfail != 0;
}
