/*---------------------------------------------------------------------
  kkcoll2.cpp : placeholders for source/cuda/gpucoll2.cu.  Collisions are
  not translated to Kokkos yet: cgpucoll_available returns 0, and the
  Fortran (gpucoll2_c.f90) stops with a message if the deck asks for
  them.  The other routines only satisfy the linker.
---------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>

static void no_coll(void) {
   printf("collisions are not in the Kokkos version\n");
   exit(1);
}
extern "C" int cgpucoll_available() { return 0; }
extern "C" void cgpucellsort2l() { no_coll(); }
extern "C" void cgpucollsame2l() { no_coll(); }
extern "C" void cgpucollinter2l() { no_coll(); }
extern "C" void cgpucollfix2l() { no_coll(); }
extern "C" void cgpufvmom() { no_coll(); }
extern "C" void cgpufvhist() { no_coll(); }
extern "C" void cgpumomx() { no_coll(); }

/* source/cuda/gpuheat2.cu (#heat_flux) is not translated either          */
extern "C" int cgpuheat_available() { return 0; }
extern "C" void cgpuhfdep2l() { no_coll(); }
extern "C" void cgpuhfget() { no_coll(); }
