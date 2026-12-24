# Electron heat conduction against OSHUN {#example_es_heat}

A sinusoidal temperature (300 +- 30 eV, `#temperature_x`) in a uniform plasma of
1e23 cm^-3, Z = 1, fixed ions, with k times the mean free path = 0.06.  The heat
flux builds up over several collision times (tau_ei = 99/omega_pe).
`#moments .true.` writes the electron moments along x, averaged between outputs.

    ./run.sh; python3 check_heat.py run

Result for t > 500: q = 0.995 of OSHUN with its full electron-electron operator
(about 2 % uncertain), kappa = 2.91 n T tau_ei/m, against 3.20 for local
Spitzer-Haerm transport.  The decay of the temperature gives the same flux
(1.5 n dT/dt = -dq/dx) to 1 %.  For 20 < t < 200 q is about 11 % below OSHUN, 1 to 1.5
times the noise level.

The reference comes from OSHUN's 1D python code.  Its `if_tridiagonal = False` option had no
effect because of a Coulomb logarithm read through a stale pointer; the
reference uses the corrected code (3.22 in the long-box limit).
