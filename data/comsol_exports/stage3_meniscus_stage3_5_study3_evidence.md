# Stage 3 meniscus execution evidence (geometry tag: stage3_5, study: 3)

## What was uploaded/extracted

Five unmodified COMSOL table exports (all from the same model file name: **`Stage 3 meniscus.mph`**, COMSOL **6.3.0.420**). Files restored byte-identical from the Project-store uploads:

1. `data/comsol_exports/stage3_meniscus_stage3_5_1_study3_table1_surface_min.txt`
   - Table 1: **Surface Minimum 1**
   - Columns: `Pc (Pa)`, `f (µm)`
   - Extracted quantity: signed interface displacement function minimum at each pressure, `f_min`.

2. `data/comsol_exports/stage3_meniscus_stage3_5_2_study3_table2_surface_integration_area_sqrt1_plus_fTx_fTy.txt`
   - Table 2: **Surface Integration 1**
   - Columns: `Pc (Pa)`, `sqrt(1+fTx^2+fTy^2) (um^2)`
   - Extracted quantity: meniscus surface metric integral (surface area factor integral) at each pressure.

3. `data/comsol_exports/stage3_meniscus_stage3_5_3_GE_study3_table7_global_evaluation_Pc_area_over_gam.txt`
   - Table 7: **Global Evaluation 1**
   - Columns: `Pc (Pa)`, `Pc*((l/2)^2-pi*d^2/16)/gam (m)`
   - Extracted quantity: algebraic expression used in the COMSOL model; not a mesh/physics residual.

4. `data/comsol_exports/stage3_meniscus_stage3_5_3_LI_study3_table3_line_integration_contactline_length_um1.txt`
   - Table 3: **Line Integration 2**
   - Columns: `Pc (Pa)`, `1 (µm)`
   - Extracted quantity: constant line length (consistent with a pinned quarter-circle pillar-top arc).

5. `data/comsol_exports/stage3_meniscus_stage3_5_3_SM_study3_table4_surface_max_gradf_dimless.txt`
   - Table 4: **Surface Maximum 1**
   - Columns: `Pc (Pa)`, `sqrt(fTx^2+fTy^2) (1)`
   - Extracted quantity: global maximum magnitude of the meniscus displacement gradient.

## Pressure sweep

`Pc` values exported: **0, 100, 200, ..., 2000 Pa**.

## Reference parameter values (user-stated; not model-verified)

From the user's Stage 3 instruction table (Global Definitions > Parameters 1).
**Provenance:** from the user's Stage 3 setup instructions; **not verified** against the saved
`.mph` or a parameter-table export (`.mph` not provided). These are reference setup values,
not model-verified values.

| Name | Stated expression / value |
| --- | --- |
| `d` | `10[um]` |
| `l` | `30[um]` |
| `hp` | `25[um]` (pillar height; use `hp`, not reserved `h`) |
| `gam` | `0.05892[N/m]` (surface tension at 100 °C) |
| `theta_r` | `15[deg]` |
| `Pc` | `0[Pa]` (suction positive) |
| `Pc_mean` | `4*gam*cos(theta_r)/(d*(4/pi*(l/d)^2-1))` ≈ **2176.56 Pa** (~2177 Pa) |
| `hmax` | `1[um]` (mesh control, not pillar height) |

Export-supported geometry cross-checks (independent of the stated Parameters list):

- Pc = 0 surface integration ≈ 205.45 µm² matches `(l/2)^2 - pi*d^2/16` for **d = 10 µm, l = 30 µm**.
- Constant line integral ≈ 7.8459 µm matches a pinned quarter-circle of radius `d/2 = 5 µm`.
- The Global Evaluation expression is consistent with stated `gam = 0.05892 N/m` when the
  geometric projected liquid area is used (consistency of the algebraic export, not `.mph`
  Parameters verification).

## Derived columns (processed evidence only)

See:

- `data/processed/stage3_meniscus_stage3_5_study3_derived.csv`
- `data/processed/stage3_meniscus_stage3_5_study3_derived_notes.md`

Derived there (not in raw exports): positive sag magnitude, `min_clearance` using stated
`hp = 25 µm` via `clearance = hp + f_min`, interface area in m², and a diagnostic angle from
surface-max `|grad f|`.

## Checks supported / not supported by the files

| Check | Status | Basis |
| --- | --- | --- |
| Zero-pressure shape | Supported by exports | `f_min(0) = 0` |
| Sag sign | Supported by exports | `f_min < 0` for `Pc > 0` |
| Clearance vs pillar base | Conditional (stated `hp`) | `hp + f_min > 0` for all exported Pc; ≈19.80 µm at 2000 Pa. Uses stated `hp=25 µm` and assumed `z=hp+f`. |
| Contact-line / mean-angle endpoint | Not demonstrated | `Pc_mean≈2176.56 Pa` from stated formula, but sweep ends at 2000 Pa; no contact-line angle export; surface-max slope at 2000 Pa (`≈2.24`) is below `tan(75°)≈3.73` and is not identified as the contact-line measure |
| Force balance | UNKNOWN | No residual / force-balance export |
| Mesh convergence | UNKNOWN | No multi-mesh evidence; `hmax` is only a stated intent |
| Numerical qualification of a meniscus cell table | Not done | Missing endpoint/admissibility/mesh evidence and model file |
| Stage 3H hydraulics | Not done | Separate from meniscus shape execution |
| Stage 3E electroosmosis | Not done | Separate from meniscus shape execution |

## Artifacts still missing / UNKNOWN

- COMSOL `.mph` location and SHA-256: **UNKNOWN / pending user input**
- Java export, solver log, screenshots: **UNKNOWN**
- Selected entities / study setup beyond table headers: **UNKNOWN**
- Mesh levels and finest-pair change for `z_min`: **UNKNOWN**
