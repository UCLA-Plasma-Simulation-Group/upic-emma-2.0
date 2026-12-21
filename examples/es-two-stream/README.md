# upic-es: two-stream instability {#example_es_two_stream}

Two cold electron beams of equal density drift through each other at
±v0 = ±3.12 dx ω_pe over immobile ions. Units and keywords are described in
`examples/es-plasma-wave/README.md`.

Cold-beam theory gives

    ω² = k²v0² + 1/2 − sqrt(2k²v0² + 1/4)    (ω_pe = 1)

which is unstable for k v0 < 1 and fastest at k v0 = sqrt(3/8) = 0.612, with
growth rate γ = 1/(2√2) = 0.354. Mode 4 of nx = 128 sits at this maximum. The
instability grows from the thermal noise; there is no driver.

## Run

```
make -f makefile-tp12 upic-es             # at the top of the repository (CPU)
cd examples/es-two-stream
./run.sh                                  # CPU, 2 ranks
./run.sh --gpu                            # upic-es-gpu (CUDA)
./run.sh --kokkos                         # upic-es-kokkos
python3 plot_two_stream.py run            # run/two_stream.png
```

## Result (CPU code, double precision, a few seconds)

- Growth rate 0.350 (fit over t = 13 to 21); theory 0.354.
- The mode saturates at t = 29, when the beams roll up into phase-space
  vortices. These merge into one large electron hole by t = 60.
- The total energy changes by at most 0.22 %.
