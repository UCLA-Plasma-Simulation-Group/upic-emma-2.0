# Inverse bremsstrahlung: flat-topped (Langdon) distribution, upic-es

    # from the top of the repository
    make -f makefile-tp12 upic-es
    mkdir -p run_ib/{results,EMF,e-CURRENT,i-CURRENT}
    cp examples/es-inverse-bremsstrahlung/input_deck_ib run_ib/input_deck
    (cd run_ib && OMP_NUM_THREADS=2 ../upic-es > upic-es.log)
    python3 examples/es-inverse-bremsstrahlung/plot_ib.py run_ib ib_distribution.png

* One MPI rank, 2 threads (the box has 2 tiles); about an hour on 2 cores.
* `results/fv_ele.dat` is written every `#Delta_t_fv`; plot_ib.py can be used while the code runs.
* Keep about 1000 particles per cell. With 64, particle noise acted like 2 to 3 times extra
  electron-electron collisions and the exponent stopped at 2.6.
* If you change `#e0` or `#omega0`, set `#px0` to -e0/omega0.
  e0 = (a0 c/v_te)(omega0/omega_pe) for `#ptx 1`.
* `source/f90/modibcoll2.f90` is a stand-in for the collision module of patch 0015; the deck uses
  the same keywords, except `#Delta_t_fv`, which is new. `#coulomb_log` must be > 0 here.
