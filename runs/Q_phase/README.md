# Q_phase — quasi-1D (2D x–z) 470 eV runs

**Question (user, 2026-11-18).** Tests A and B (`runs/F_phase/FALSE_SHOCK_AUDIT.md`) put the
false shock on an ion-acoustic instability at the leading edge of the fast-ion beam. That mode
is unstable at 470 eV, where front v_beam/v_te ≈ 4.9, and Landau-damped at 15 keV (≈ 3.0).
1D forces its wave vector along z. **Does the false shock survive when the mode can go
oblique / k‖B?** If it does, it is robust physics of the real-c plasma. If it does not, it
is largely a 1D artifact, and the honest production run is quasi-1D at 470 eV.

**Design.** These are twins of `R1_470eV_s3f8_t2`:
- physics and numerics are the production run's: dz = dx = 0.0375 d_e, dz/λ_D,amb 0.758,
  shape 3, filter 8, collisions, heater, injector;
- cut to 12 d_i0 and t·ω_ci0 = 0.6 (the 1D notch appears after ~0.36);
- 2D x–z, periodic in x, which is along B₀, so k‖B is allowed;
- ppc 4 × 4 = 16 per cell;
- the 2D CFL gives √2 more steps (3,373,524);
- binary: tag `A2D` (`warpx-cda/build_pm_a2d/bin/warpx.2d`, the same acc2d6621 source and
  flags as build A, with `WarpX_DIMS=2`);
- the deck generator's 2D path is `geometry.dims: 2` plus `geometry.transverse_cells`,
  `numerics.ppc_transverse`, a list `max_grid_size`, `diagnostics.particle_fraction` and
  `diagnostics.field_coarsening`. 1D decks are byte-identical (checked on fs_470eV_dz0202_t1).

| run | width | macroparticles | GPUs | est. cost | role |
|---|---|---|---|---|---|
| `q2_470eV_nx8` | 8 cells = 65 nm, narrower than the ~340 nm mode | 9.2×10⁶ | 1 (shared) | ~10–20 GPU-h | option 0: must reproduce 1D; validates the 2D deck (watch PN for the injector's slab density) |
| `q2_470eV_nx128` | 128 cells = 1.04 µm (~3 mode λ, 0.43 d_e0) | 1.47×10⁸ | 4 (regular, one node, 4 z boxes) | ~35–85 h wall, ~35–85 node-h | option A |

Launch (from the main checkout, after it has these files):

    perlmutter/submit_chain.sh runs/Q_phase/q2_470eV_nx8   --binary A2D --segments 1
    perlmutter/submit_chain.sh runs/Q_phase/q2_470eV_nx128 --binary A2D --gpus 4 --qos regular --segments 3

## Verdicts

| run | status | false shock (by eye) |
|---|---|---|
| `q2_470eV_nx8` | done 2026-11-21 (job 61674036, 16 h 44 m, 0.016 s/step) | **false shock forms, equivalent to 1D** (user, 2026-11-22). Validates the 2D deck: injected/initial macroparticle weight 0.500, as in 1D |
| `q2_470eV_nx128` | done 2026-11-27 (chain 61727835–36, 4 GPUs; seg 1 47.8 h at 0.054 s/step, seg 2 15.0 h at 0.016 s/step); movies `media/Q_phase/q2_470eV_nx128/` (151 dumps, to t·ω_ci0 0.6) | **NO false shock** (user, 2026-12-02) |

**Bugs found by the nx8 check (all fixed).**
1. 2D `target_injector.lo/hi` need one value per dimension (4560961).
2. AMReX applies only the FIRST value of a multi-valued `amr.max_grid_size`, which gave 4472 8×8
   boxes at 1.4 s/step. The fix is per-direction `max_grid_size_x/_y` (a971e5a).
3. The `kinshock.io` field reader assumed 1D. It now averages 2D fields over x (e7b1cb5).

## Outcome (2026-12-02): the false shock is a 1D artifact

`q2_470eV_nx128` (128 cells = 1.04 µm ≈ 3 mode wavelengths wide) does **not** form the false
shock to t·ω_ci0 = 0.6. Its nx8 twin (65 nm wide, narrower than the ~340 nm beam-front
ion-acoustic mode) forms it exactly as in 1D. Physics, numerics, grid, ppc and clock are
identical; only the transverse width differs. So the mechanism found in tests A and B
(`runs/F_phase/FALSE_SHOCK_AUDIT.md`) is real, but its growth into the non-detaching cliff
needs 1D. A 1D run forces the beam-front ion-acoustic mode to propagate along the flow (k ∥ z).
Once it can go oblique, or have k along B, it does not build the cliff.

Open, before treating quasi-1D as the 470 eV production geometry:
1. Width convergence: nx 256 (2.1 µm) should also be clean.
2. Length: run to t·ω_ci0 ≈ 2, as the 1D production runs do, to see the shock itself form.
3. Whether the paper-relevant observables (compression, reflected ions, B pile-up) match the
   47 keV / PSC-matched runs.
