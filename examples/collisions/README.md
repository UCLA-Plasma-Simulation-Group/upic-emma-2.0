# Binary collisions {#example_coll}

`#collisions .true.` adds binary Coulomb collisions to `upic-emma` and
`upic-es` (module modmpcoll2, CPU only): electron-electron, electron-ion and
ion-ion.  With `#moving_ions .false.` the electrons scatter elastically on the
immobile ion background; with adiabatic electrons only the ions collide.

## Method

* Random pairs inside each grid cell (Takizuka and Abe, J. Comput. Phys. 25,
  205 (1977)), all three velocity components.
* One deflection per pair and step, from the cumulative small-angle
  distribution of Nanbu, Phys. Rev. E 55, 4642 (1997).
* `upic-emma`: relativistic, in the centre-of-momentum frame of the pair
  (Perez et al., Phys. Plasmas 19, 083104 (2012)); `upic-es`: Galilean.
* Between like particles, energy and momentum are conserved to round-off in
  every pair, as they are between electrons and ions of Z = 1.  For Z > 1 an ion macro particle has 1/Z of an
  electron's weight; the electron is then changed with probability 1/Z and
  energy and momentum are conserved on average.

## Normalization

The PIC equations need only ratios to ω_pe.  Collisions also depend on the
number of electrons in a cubic unit of length, N0 = n0 L0³:

    n0 = eps0 me omega_pe_MKS² / e²       density that is 1 in the code
    L0 = c/omega_pe                       upic-emma, #units EM
    L0 = sqrt(Te/mc²)/ptx c/omega_pe      upic-es (the cell size dx)

and the momentum-loss rate at relative speed g (code units, μ in me) is

    nu/omega_pe = Za² Zb² lnΛ n_b / (4 π N0 μ ma g³)

Density 1 is the box-averaged electron density, whatever `density_x` and
`density_y` are: `omega_pe_MKS` must belong to that average and not to the peak.
`upic-es` measures length in cells, so that ω_pe does not fix the cell size in
metres; it also needs the temperature that belongs to `ptx` (`#Te_keV`).

The Coulomb logarithm is `#coulomb_log`, or, with 0, max(2, ½ ln(1 + λD²/b²))
from the initial temperatures and densities, constant during the run; b is the
larger of the classical and the quantum impact parameter.  The start of the
log lists n0, L0, the logarithms and the thermal rates.

## Choosing the step

Pairs with a small relative speed scatter strongly (the rate goes as 1/g³); if
s = ν dt exceeds 1 they are simply made isotropic and the relaxation comes
out too slow.  The code warns when the mean s is above 0.05.  With mobile ions
of charge Z the s of an electron-ion pair is Z times larger (see the weights
above).  Collisions cost several pushes, so use `#ncoll` where they are slow.
There is no low-temperature (degenerate or strongly coupled) correction.

## Examples

    ./run.sh es                                # upic-es, about a minute on 2 cores
    python3 check_collisions.py run_es         # Tx(t) of an anisotropic plasma
    ./run.sh em                                # upic-emma
    python3 check_collisions.py run_em         # decay of an electron drift

Both use Z = 13, where scattering on the ions dominates and has an exact
solution.  Largest differences on 2 ranks: 0.003 in Tx (which falls from 1.30
to 1.16) and 0.007 in the drift (from 1 to 0.67).  Without collisions Tx and
the drift stay constant to 0.0005.

`make -f makefile-tp12 test-coll` checks the operator alone against analytic
slowing, isotropization and temperature-equilibration rates.
