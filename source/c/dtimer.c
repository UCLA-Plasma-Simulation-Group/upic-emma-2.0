/**
 * @file dtimer.c
 * @brief Wall-clock timer used by all UPIC-EMMA routines (C, callable from Fortran as dtimer).
 */
#include <stdio.h>
#include <sys/time.h>

/**
 * @brief Starts or reads a wall-clock timer based on gettimeofday().
 * @param[out]    time   elapsed time in seconds since the clock was initialized (set when icntrl = 1)
 * @param[in,out] itime  saved clock value: written when icntrl = -1, read when icntrl = 1
 * @param[in]     icntrl -1 = initialize the clock, 0 = do nothing, 1 = read the elapsed time
 */
void dtimer(double *time, struct timeval *itime, int icntrl) {
/* this subroutine performs timing
   input: icntrl, itime
   icntrl = (-1,0,1) = (initialize,ignore,read) clock
   clock should be initialized before it is read!
   time = elapsed time in seconds                   */
   long oss, usec;
   const double tick = 1.0/1000000.0;
   struct timeval jclock, nclock;
   if (!(icntrl)) 
      return;
   if (icntrl==1)
      goto L10;
/* initialize clock              
   calculate time elapsed in microseconds */
   oss = gettimeofday(&jclock,NULL);
   *itime = jclock;
   return;
/* read clock and write time difference from last clock initialization
   calculate time elapsed in microseconds                              */
L10: oss = gettimeofday(&nclock,NULL);
   jclock = *itime;
   usec = nclock.tv_usec - jclock.tv_usec;
   *time = (nclock.tv_sec - jclock.tv_sec) + usec*tick;
   return;
}

/**
 * @brief Fortran binding of dtimer (call dtimer(dtime, itime, icntrl) from Fortran).
 * @param[out]    time   elapsed time in seconds (double precision)
 * @param[in,out] itime  integer array of 4 elements holding the saved clock value
 * @param[in]     icntrl -1 = initialize the clock, 0 = do nothing, 1 = read the elapsed time
 */
void dtimer_(double *time, unsigned long *itime, int *icntrl) {
/* in Fortran, itime is an array of two or four integers */
   dtimer(time,(struct timeval *)itime,*icntrl);
   return;
}
