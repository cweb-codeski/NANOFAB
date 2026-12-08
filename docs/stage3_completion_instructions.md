# Instructions: Complete Stage 3 (meniscus shape, 3H, 3E)

Canonical physics and rationale: `docs/comsol_unit_cell_guide.md` §8 (and §5 / §7 for the
flat-top parents). Current inventory of Chase’s partial run:
`data/reported/stage3_chase_from_model_file.md`. Cell-table packaging:
`docs/cell_table_contract.md`. Hand bounds: `python analysis/case_hand_checks.py` (Sec. A).

These instructions are for finishing Stage 3 on the **reference cell** first
(`d/l/hp = 10/30/25 µm`), then duplicating for the proposed cell (`20/50/40 µm`). Do not transfer
numbers between cases.

---

## Goal

Produce, for each case, a Pc-resolved package that answers:

1. **Shape (Stage 3).** What meniscus does each Pc produce, and where is the physical endpoint?
2. **3H.** How does passive permeability `K(Pc)` change on that meniscus (shear-free and no-slip)?
3. **3E.** How do EO factors `F(Pc)` and `Ũ(Pc)` change on that meniscus?

Stage 4 (`h_e(Pc)`) and Stage 5 property tables must not start until this package is recorded and
the endpoint is an explicit, documented choice.

---

## Starting point (reference)

| Item | Location / status |
| --- | --- |
| Working model | `D:\NANOFAB\COMSOL\Stage 3 meniscus.mph` (sha256 `f31ef5ee…81a3a`) |
| Already solved | Gb meniscus PDE, Pc = 0…2000 Pa / 100 Pa, single `hmax = 1 µm` |
| Already organized | `data/comsol_exports/stage3_raw_chase/`, `data/processed/stage3_meniscus_ref_d10_l30_h25_derived.csv` |
| Not done | endpoint, mesh study, liquid volume, mean edge angle, 3H, 3E, `.java` archive |

**Before any new solve:** File > Save As `ref_stage3_meniscus.mph` (do not overwrite the 2026-11-23
file until its sha256 is re-checked). Compact History and keep a `.java` copy under
`comsol/unit_cell/`. Fix parameter **descriptions** only: `l` = pitch, `hp` = height (values stay
10/30/25). Delete or rebuild malformed Table 6 (headers used `1/2` instead of `l/2`).

---

## Prerequisites

| Prerequisite | Why | Gate |
| --- | --- | --- |
| Stage 1 flat-top K on the same geometry | Pc = 0 recovery for 3H | reference K ≈ 2.97e-11 m² recorded |
| Named selections (`top_liquid`, `floor`, `pillar_wall`, `inlet`, `outlet`, `sym_y`, pinned edge) | every BC and integral | Report / screenshot of boundary numbers |
| Stage 2A flat-top EO (R1–R4) | Pc = 0 recovery for 3E; 3E is meaningless without it | COMSOL Stage 2A still PROPOSED — finish 2A before claiming 3E complete |
| `gam`, `theta_r`, `mu0` from guide §3 | endpoint and K normalization | use case parameters, not ad-hoc values |

You may finish **shape + 3H** before Stage 2A. Do **not** mark Stage 3 complete until 3E is done
(or explicitly deferred with a written reason in `MODEL_STATUS.md`).

---

## Part A — Finish the meniscus shape

### A1. Physics (confirm / correct)

On `top_liquid`, General Form Boundary PDE, dependent variable `f` [m]:

```text
conservative flux:  −∇_T f / sqrt(1 + |∇_T f|²)
source:             −Pc/gam
Dirichlet:          f = 0 on the pinned pillar-top edge
symmetry edges:     zero normal flux
```

**Sign test (non-negotiable):** Pc > 0 must give `f < 0` (meniscus sags). If f rises, the source
sign or normal convention is wrong — fix it; do not flip results by hand.

Deforming Domain / Prescribed Mesh Displacement:

| Boundary | Displacement |
| --- | --- |
| `top_liquid` | `dz = f` (dx = dy = 0) |
| `floor` | `dz = 0` |
| x-planes | `dx = 0` |
| y-planes | `dy = 0` |
| `pillar_wall` | `dx = dy = 0` |

Physics that later use this mesh (3H, 3E, Stage 4) must evaluate on the **deformed (spatial)
frame**. Confirm liquid volume **decreases** as Pc rises.

### A2. Sweep

1. Coarse continuation: `Pc = range(0, 100, 2000)` (already done).
2. Extend through and slightly past the expected mean endpoint:
   - reference Eq. 3: `Pc_mean ≈ 2177 Pa` (`dp_dry` with **`l/d`**, not `1/d`).
   - proposed: use the case’s Eq. 3 value from `case_hand_checks.py`.
3. Near the end (last ~300 Pa), refine to ≤ 25 Pa steps (or adaptive continuation).
4. Stop only after both are identified (even if one lies beyond the other):
   - **mean criterion:** mean `sin β` along the pinned edge = `cos(theta_r)`;
   - **local criterion:** max local `sin β` = `cos(theta_r)`.

Floor contact (`min_clearance → 0`) is not expected (~10–20% of hp sag). If it appears earlier
than Eq. 3, stop and record it as a geometry/endpoint conflict.

### A3. Exports per Pc (every mesh in the mesh study)

One CSV, header naming model file, COMSOL version, date, case, selections, expressions:

| Column | Expression / definition | Unit |
| --- | --- | --- |
| `Pc_Pa` | parameter | Pa |
| `hmax_um` | mesh parameter | µm |
| `dof` | solver | — |
| `f_min_m` | surface minimum of `f` on `top_liquid` | m |
| `min_clearance_m` | `hp + f_min` | m |
| `V_liquid_m3` | volume integral of 1 over liquid domain (deformed) | m³ |
| `interface_area_m2` | ∫ `sqrt(1+fTx²+fTy²)` on `top_liquid` | m² |
| `edge_length_m` | ∫ 1 on pinned edge | m |
| `sin_beta_mean` | (∮ `sin β` ds) / edge_length | — |
| `sin_beta_max` | from max local slope: `S/sqrt(1+S²)`, `S = max sqrt(fTx²+fTy²)` | — |
| `force_lhs_m` | ∮ `sin β` ds on pinned edge | m |
| `force_rhs_m` | `Pc * A_liquid / gam`, `A_liquid = (l/2)² − π d²/16` | m |
| `force_rel_err` | `|lhs − rhs| / rhs` (rhs = 0 → 0) | — |

Save unedited as:

```text
data/comsol_exports/ref_stage3_shape_<initials>.csv
```

### A4. Mesh study (shape)

At least three `hmax` levels (reference suggestion: `2, 1, 0.5 µm`; add `0.25` if memory allows).
Report finest-pair relative change of `f_min` / `min_clearance` **at the recorded endpoint**
(guide cites V2019 Table A1 ~1.1e-4 as an observation, not a bound). Target for a qualified
table: ≤ 1e-3 (`docs/cell_table_contract.md`).

Evaluate every Derived Value on the **parametric solutions dataset** with All parameters — not
on a single “Solution 1” leftover from an earlier study (Stage 2 lesson).

### A5. Record the endpoint (required deliverable)

Write a short note (in the export header comment or
`data/reported/ref_stage3_endpoint_<initials>.md`) that states:

| Field | Content |
| --- | --- |
| `Pc_mean_Pa` | Pc where mean `sin β` = `cos(theta_r)` |
| `Pc_local_Pa` | Pc where max local `sin β` = `cos(theta_r)` |
| `Pc_end_Pa` | **chosen** Stage-6 / table cutoff |
| `choice_rationale` | e.g. “local depinning (conservative)” or “V2019 Eq. 3 mean (replication)” |
| `clearance_at_end_m` | value at `Pc_end` |
| `force_rel_err_at_end` | must be ≤ 1e-4 at the working mesh, or explained |

The last CSV row is **not** an endpoint.

### A6. Pass criteria (shape)

| Check | Requirement |
| --- | --- |
| Sign | Pc > 0 ⇒ f_min < 0 |
| Pc = 0 | f ≡ 0 within solver noise; clearance = hp |
| Volume | V_liquid strictly decreasing in Pc |
| Force identity | ≤ 1e-4 relative at working mesh (all Pc > 0) |
| Edge length | within ~0.2% of `π d / 4` (quarter cell) |
| Endpoint | both mean and local Pc reported; `Pc_end` chosen explicitly |
| Floor | clearance > 0 at `Pc_end` (or conflict documented) |
| Mesh | ≥ 3 levels; finest-pair change of clearance at `Pc_end` ≤ 1e-3 |

---

## Part B — Stage 3H: passive K(Pc)

### B1. Setup

In the same model (or Save As `ref_stage3H_flow.mph` sharing the deformed mesh):

1. Laminar Flow / Stokes on the **liquid** domain, spatial frame.
2. BCs as Stage 1, but on the deformed top:

| Selection | Shear-free run | No-slip run |
| --- | --- | --- |
| `inlet` | Pressure `dp`, Normal flow | same |
| `outlet` | Pressure 0, Normal flow, no suppress backflow | same |
| `sym_y` | Symmetry | same |
| `floor`, `pillar_wall` | Wall no-slip | same |
| `top_liquid` | **Symmetry** (shear-free) | **Wall no-slip** |

3. `dp = 1[Pa]` for the main table (superficial Stokes K). Optional: repeat at one device-scale
   Δp from Stage 1Q if that study exists.
4. Study pattern that avoids fighting the nonlinear meniscus every time:
   - Step/study that solves **only** `gb` (+ mesh motion) over Pc; then
   - Stationary `spf` with *Values of variables not solved for* / deformed configuration taken
     from the meniscus solution at that Pc  
   **or** a two-step parametric sweep if your license/version supports it cleanly.
5. Confirm at Pc = 0: K matches Stage 1 within the Stage 1 mesh error (shear-free) and matches
   the Stage 1Q no-slip bracket (no-slip top).

### B2. Exports

| Column | Notes |
| --- | --- |
| `Pc_Pa`, `hmax_um`, `dof`, `top_bc` (`shear_free` / `no_slip`) | identifiers |
| `dp_Pa`, `mu_Pa_s` | must be stated (reference μ = 2.816e-4 at 100 °C unless case says otherwise) |
| `Q_out_m3_s`, `Q_in_m3_s` | outlet / inlet integrals of normal velocity |
| `A_out_m2` | ∫1 on outlet; on deformed mesh this is **not** exactly `(l/2)*hp` — record the measured area |
| `K_bulk_m2` | `K = mu * Q_out / (hp * dp)` using the **flat-top Stage 1 normalization** (superficial, cell footprint height `hp`). Do not silently switch to deformed height |

File:

```text
data/comsol_exports/ref_stage3H_K_<initials>.csv
```

Process with the Stage 1 script pattern (or extend it): one row per Pc × mesh × `top_bc`.

### B3. Pass criteria (3H)

| Check | Requirement |
| --- | --- |
| Pc = 0, shear-free | K within Stage 1 finest-pair band |
| Pc = 0, no-slip | K / K_shear-free near the flat analytical bracket (~0.69 ref) |
| Trend | K decreases as Pc increases (both BCs) |
| Mass | \|Q_in − Q_out\| / Q_out ≤ 1e-6 (Stokes) |
| Mesh | finest-pair change of K at `Pc_end` ≤ 1e-3 |
| Bracket | both `shear_free` and `no_slip` tables delivered as **separate** datasets |

---

## Part C — Stage 3E: EO on menisci

**Gate:** Stage 2A flat-top R1–R4 must pass on this geometry first (`docs/comsol_unit_cell_guide.md`
§7). 3E reuses that setup on the deformed mesh.

### C1. Setup

Save As `ref_stage3E_eo.mph` from the Stage 2A model **or** add Electric Currents + EO slip to the
Stage 3 model. Requirements:

1. Meniscus deformation active (same as Part A).
2. Electric Currents (or Laplace fallback) in the liquid; insulating walls; `dV = E0*(l/2)`.
3. HS slip on `pillar_wall` and `floor` using tangential projection (Stage 2A variables
   `Exw…Enw`).
4. `top_liquid`: shear-free for the baseline curved run; one no-slip check at `Pc_end` (curved
   analogue of R4).
5. Two-step study: electric → flow, with parametric Pc (and mesh) sweep.
6. Keep `Euni` switch (Case B solved field vs Case A uniform) — at least R1/R2 at Pc = 0 and at
   `Pc_end`.

### C2. Run list (minimum)

| Run | Pc | Settings | Expectation |
| --- | --- | --- | --- |
| E0 | 0 | Stage 2A R1 replay on this file | recovers flat Ũ, F |
| E1 | sweep 0 → `Pc_end` | Case B, ζ_p = ζ_f, shear-free top | **Ũ·F ≠ 1 in general**; report both |
| E2 | 0 and `Pc_end` | Case A vs Case B | R(Pc) = Q_A/Q_B |
| E3 | `Pc_end` | floor-only / pillar-only ζ (linearity) | Q_floor + Q_pillar = Q_both |
| E4 | `Pc_end` | no-slip top | EO reduction vs E1 |
| E5 | one Pc | E0 → −E0; ζ → 0 | reversal / zero flow |

Full Stage 2A R-list on every Pc is optional; the table that Stage 5 needs is E1 (and E2 at
enough points to see trend).

### C3. Exports

Same columns as Stage 2A §7, plus `Pc_Pa`:

```text
case_id, run_id, Pc_Pa, Euni, zeta_p, zeta_f, top_bc, hmax, dof,
E0, dV, dp, Q_out, Q_in, I_out, I_in, P_joule, A_out, wall_normal_u
```

Derived (Python or spreadsheet):

```text
U_sup = Q_out / ((l/2) * hp)          # same superficial normalization as flat
Ũ     = U_sup / (mueo * E0)
F     = sig * hp * dV / I_out         # quarter-cell form from §7
```

File:

```text
data/comsol_exports/ref_stage3E_eo_<initials>.csv
```

### C4. Pass criteria (3E)

| Check | Requirement |
| --- | --- |
| Pc = 0 | recovers Stage 2A R1 within mesh error (Ũ·F ≈ 1) |
| Pc > 0 | Ũ, F reported; **do not force** Ũ·F = 1 |
| Current / mass | \|I_in − I_out\|/I_out and \|Q_in − Q_out\|/Q_out ≤ 1e-3 |
| Mesh | finest-pair change of Ũ at `Pc_end` ≤ 1e-3 |
| Linearity / reversal | E3, E5 within solver tolerance |
| Documentation | state that similitude failure on curved tops is expected |

Pujahari et al. (2022) curved-meniscus numbers are **context only**, not a pass/fail benchmark for
the solved-field case.

---

## Part D — Package and record

### D1. Files to hand in

| Deliverable | Path / name |
| --- | --- |
| Models | `ref_stage3_meniscus.mph`, `ref_stage3H_flow.mph`, `ref_stage3E_eo.mph` (or one combined file if clearly partitioned by studies) |
| Java / report | Compact History `.java` under `comsol/unit_cell/` |
| Raw exports | `data/comsol_exports/ref_stage3_*.csv` (unedited) |
| Endpoint note | `data/reported/ref_stage3_endpoint_<initials>.md` |
| Status | new rows in `comsol/unit_cell/README.md` and `MODEL_STATUS.md` |

### D2. Import toward Stage 5 (after checks pass)

Build a raw-export manifest (`docs/cell_table_contract.md`) with:

- `meniscus.csv` from Part A (`min_clearance_m`, `interface_area_m2`, contact-angle measure from
  edge angle, `admissible`, cut at `Pc_end`);
- `hydraulic.csv` from Part B (`K_bulk_m2` vs Pc, separate datasets per `top_bc`);
- EO factors as an additional table or metadata until the contract gains an official EO schema
  (do not hide F/Ũ inside K).

```powershell
python analysis/import_cell_tables.py --manifest PATH --output data/processed/cell_tables/DATASET_ID
```

Do not write non-physical / unfinished roles under `data/processed/cell_tables/`.

### D3. Proposed cell

Only after reference Part A–C pass: Save As `prop_stage3_*.mph`, change `d,l,hp` (and mesh list),
rebuild geometry, re-measure volumes, and repeat. Never reuse reference K(Pc) or Ũ(Pc).

---

## Suggested order of work

```text
1. Save As + fix labels + archive .java
2. Part A: extend Pc, add volume + mean sin β, mesh study, record Pc_end
3. Part B: 3H shear-free K(Pc), then no-slip K(Pc)
4. Finish Stage 2A flat (if not done)
5. Part C: 3E E0 recovery, then E1 sweep, then E2–E5 spot checks
6. Part D: README / MODEL_STATUS / optional cell_tables import
7. Duplicate for proposed case
```

---

## What “Stage 3 complete” means

All of the following are true for a case:

- [ ] Shape tables exist with mesh evidence through a **recorded** `Pc_end`
- [ ] Force identity ≤ 1e-4; volume decreases; sign test passed
- [ ] 3H: `K(Pc)` for shear-free and no-slip; Pc = 0 recovers Stage 1; K falls with Pc
- [ ] 3E: `F(Pc)`, `Ũ(Pc)` with Pc = 0 recovering Stage 2A; curved similitude departure reported
- [ ] Raw exports + `.java` + README/MODEL_STATUS rows committed or archived with checksums
- [ ] No Stage 4 run is labeled using these tables until the above are done

Anything less stays labeled **partial** (`STORED_DERIVED` / `PROPOSED`), as in the 2026-12-08
inventory.
