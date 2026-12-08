# Stage 3 (Chase): meniscus model inventory

Inspected 2026-12-08 from `D:\NANOFAB\COMSOL\Stage 3 meniscus.mph`
(COMSOL 6.3.0.420, modified 2026-11-23, sha256
`f31ef5eecffced1f3e6e4181a230cc6df3f1229aa7cb54e20fb07042f8b81a3a`).

**Repo status before this note:** Stage 3 was listed as PROPOSED only. No Stage 3
exports existed under `data/comsol_exports/`, no processed meniscus table, and
`MODEL_STATUS.md` still said Stages 3–6 were PROPOSED. The `.mph` and five text
exports lived only on `D:\NANOFAB\COMSOL\`.

Raw copies (unmodified except renamed) are now in
`data/comsol_exports/stage3_raw_chase/`. A joined derived table is
`data/processed/stage3_meniscus_ref_d10_l30_h25_derived.csv`.
Table 5 (force LHS) was reconstructed from embedded `.mph` table data because it
was never exported beside the model; Table 6 is incomplete/malformed in the model.

## Model setup (from file)

| Item | Finding |
| --- | --- |
| Case | reference geometry values: `d = 10[um]`, `l = 30[um]`, `hp = 25[um]` |
| Parameter descriptions | **swapped labels**: `hp` is described as "pillar pitch" and `l` as "pillar height". Values themselves match the reference case |
| Fluid/capillary params | `gam = 0.05892[N/m]`, `theta_r = 15[deg]`, `Pc` suction-positive |
| Mesh control | `hmax = 1[um]` (single value; no mesh sweep stored in the parametric study) |
| Physics | General Form Boundary PDE (`gb`) + Laminar Flow (`spf`) present |
| Mesh motion | Deforming Domain + Prescribed Mesh Displacement present; Moving Mesh plot group present |
| Studies | Study 1, Study 2, Study 3 = Parametric Sweep + PDE stationary |
| Sweep | `Pc = range(0, 100, 2000)` Pa (21 points) |

## Exported / recoverable outputs (meniscus shape only)

| Source | Quantity | Notes |
| --- | --- | --- |
| Table 1 / `stage3_5_1_…` | `min(f)` [µm] | Sign test passes: Pc > 0 → f < 0 |
| Table 2 / `stage3_5_2_…` | ∫ `sqrt(1+fTx²+fTy²)` [µm²] | interface area proxy |
| Table 3 / `stage3_5_3_LI…` | edge length ∫1 [µm] | 7.8459 µm vs πd/4 = 7.8540 µm |
| Table 4 / `stage3_5_3_SM…` | `max sqrt(fTx²+fTy²)` | max local slope |
| Table 5 (from `.mph`) | Line Integration 3 | force-identity LHS candidate; matches RHS to ~4e-4 |
| Table 6 (from `.mph`) | incomplete | only 9 rows; headers use `1/2` not `l/2` (typo) |
| Table 7 / `stage3_5_3_GE…` | `Pc*((l/2)²−πd²/16)/gam` [m] | analytical RHS of force identity |

Derived highlights at Pc = 2000 Pa:

- sag = 5.197 µm (20.8% of hp); clearance = 19.803 µm (floor contact not approached)
- max local `sin β` ≈ 0.913 < `cos θ_r` ≈ 0.966 → **local depinning not reached** in this sweep
- V2019 Eq. 3 mean endpoint for these parameters ≈ **2177 Pa** (beyond the sweep)
- force-identity relative error ≈ **3.9e-4** (guide target ≤ 1e-4; residual consistent with edge-length discretization)

PNG screenshots beside the model (`study 1 PC = 0.png`, `study 2 pc = 500.png`,
`study 3 pressure sweep*.png`) are qualitative only; dated 2026-11-17, before the
2026-11-23 table exports.

## What is already recorded now

| Artifact | Location | Label |
| --- | --- | --- |
| Raw text exports (5 files) | `data/comsol_exports/stage3_raw_chase/` | STORED_DERIVED raw |
| Table 5/6 reconstructions | same folder | reconstructed from `.mph` |
| Joined Pc table | `data/processed/stage3_meniscus_ref_d10_l30_h25_derived.csv` | PROJECT_DERIVED |
| This inventory | `data/reported/stage3_chase_from_model_file.md` | reported |

Still **not** a qualified `docs/cell_table_contract.md` meniscus dataset (no admissible
endpoint choice, no mesh evidence package, not imported under `data/processed/cell_tables/`).

## Missing for Stage 3 completion (guide §8)

### A. Finish the meniscus-shape stage (partially done)

1. Extend Pc sweep through the physical endpoint (~2177 Pa mean / local-depinning Pc), with finer steps near the end.
2. Record the Stage-6 endpoint choice with evidence (mean Eq. 3 vs local edge angle); do not treat “last row” as the endpoint.
3. Export **liquid volume** vs Pc (must fall as Pc rises on the deformed mesh).
4. Export **mean** edge slope / mean `sin β`, not only the surface-maximum slope.
5. Mesh study on `z_min` / clearance at the endpoint (guide cites V2019 Table A1 ~1e-4); currently only `hmax = 1 µm`.
6. Document / re-export Table 5 expression explicitly; discard or fix Table 6 (`1/2` typo).
7. Fix parameter **descriptions** (`l` ↔ `hp` labels) without changing values.
8. Archive a Compact History `.java` copy under `comsol/unit_cell/` and keep the `.mph` sha256 in the unit-cell README.

### B. Stage 3H — not done

- Solve Stokes/NS on the deformed geometry: `K(Pc)` for **shear-free** and **no-slip** tops.
- Checks: Pc = 0 recovers Stage 1 K; K falls as Pc rises.

### C. Stage 3E — not done

- EO on deformed menisci: `F(Pc)`, `Ũ(Pc)`, floor/pillar shares; expect `Ũ·F ≠ 1`.
- Requires Stage 2A flat-top baseline first (still PROPOSED in COMSOL).

### D. Packaging for later stages

- Contract meniscus.csv with `min_clearance_m`, `interface_area_m2`, contact-angle measure, `admissible`, and a recorded `pressure_interval_Pa` cut at the chosen endpoint.
- Only then can Stage 4 (`h_e(Pc)`) and Stage 5 property tables proceed on curved interfaces.
