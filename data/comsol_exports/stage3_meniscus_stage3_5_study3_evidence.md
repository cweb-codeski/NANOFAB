# Stage 3 meniscus execution evidence (geometry tag: stage3_5, study: 3)

## What was uploaded/extracted

Five unmodified COMSOL table exports (all from the same model file name: **`Stage 3 meniscus.mph`**, COMSOL **6.3.0.420**):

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
   - Extracted quantity: algebraic expression used in the COMSOL model; not sufficient alone as a mesh/physics residual.

4. `data/comsol_exports/stage3_meniscus_stage3_5_3_LI_study3_table3_line_integration_contactline_length_um1.txt`
   - Table 3: **Line Integration 2**
   - Columns: `Pc (Pa)`, `1 (µm)`
   - Extracted quantity: constant line length used by the model (for this geometry it is consistent with a pinned quarter-circle pillar-top arc length).

5. `data/comsol_exports/stage3_meniscus_stage3_5_3_SM_study3_table4_surface_max_gradf_dimless.txt`
   - Table 4: **Surface Maximum 1**
   - Columns: `Pc (Pa)`, `sqrt(fTx^2+fTy^2) (1)`
   - Extracted quantity: global maximum magnitude of the meniscus displacement gradient at each pressure.

## Pressure sweep

`Pc` values exported: **0, 100, 200, ..., 2000 Pa**.

## Geometry inferred from exports (d, l)

From the Pc = 0 surface integration:
`sqrt(1+fTx^2+fTy^2)` integrates to the projected liquid footprint area, which matches:

`(l/2)^2 - pi*d^2/16 ≈ 205.4 µm^2`  → **d ≈ 10 µm, l ≈ 30 µm**.

From the line integration (constant length ≈ 7.8459 µm), which is consistent with a pinned **pillar-top quarter-circle arc** for **d = 10 µm**.

**Pillar height `hp` / `h` is NOT present in the uploaded table exports**, so minimum clearance above the pillar base cannot be numerically established from these files alone.

## Derived columns (processed evidence)

`data/processed/stage3_meniscus_stage3_5_study3_derived.csv` was computed only from the exported tables:

- `f_min_um_signed` from Table 1 (`f (µm)`)
- `sag_um_pos = -f_min_um_signed` (positive sag magnitude)
- `interface_area_m2 = (Table 2 value in um^2) * 1e-12`
- `slope_max_dimless` from Table 4

`min_clearance_m_above_pillar_base` and contact-angle/admissibility columns are therefore **UNKNOWN** for now (missing `hp` and the required meniscus-limit/endpoint exports).

## Evidence gaps (what remains UNKNOWN)

The repo does not include the following run artifacts, and the exports above do not provide enough information to fill them:

- COMSOL `.mph` model file, Java export, solver log, and screenshots (location + checksums: **UNKNOWN**; solver setup + mesh convergence: **UNKNOWN**)
- Demonstrated endpoint at `Pc_max` / receding-angle criterion (contact-line criterion): **UNKNOWN**
- Meniscus admissibility flag(s) for each Pc state: **UNKNOWN**
- Mesh convergence of the meniscus interface minimum: **UNKNOWN**

