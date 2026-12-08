# Derived Stage 3 meniscus columns (processed only)

Source exports (unmodified): `data/comsol_exports/stage3_meniscus_stage3_5_*`.
Companion table: `data/processed/stage3_meniscus_stage3_5_study3_derived.csv`.

## Reference parameter values (user-stated; not model-verified)

Taken from the user's Stage 3 setup instructions (Global Definitions > Parameters 1).
**Provenance:** from the user's Stage 3 setup instructions; **not verified** against the saved
`.mph` or a parameter-table export, because the `.mph` was not provided.

| Name | Stated value | Notes |
| --- | --- | --- |
| `d` | `10[um]` | Also consistent with export footprint / arc-length integrals |
| `l` | `30[um]` | Also consistent with export footprint integral |
| `hp` | `25[um]` | Pillar height (not COMSOL reserved `h`) |
| `gam` | `0.05892[N/m]` | Surface tension at 100 °C |
| `theta_r` | `15[deg]` | Receding contact angle |
| `Pc` | `0[Pa]` | Capillary suction, positive |
| `Pc_mean` | `4*gam*cos(theta_r)/(d*(4/pi*(l/d)^2-1))` | Mean-angle dryout estimate ≈ **2176.56 Pa** (~2177 Pa) |
| `hmax` | `1[um]` | Mesh-size control parameter (not pillar height); mesh evidence still UNKNOWN |

Algebraic identity check: the stated `Pc_mean` expression equals V2019 Eq. (3)
`gam*pi*d*cos(theta_r)/(l^2 - pi*d^2/4)` for this geometry (**2176.56 Pa**).

The Global Evaluation export `Pc*((l/2)^2-pi*d^2/16)/gam` is consistent with
`gam = 0.05892 N/m` when the geometric projected liquid area is used
(`(l/2)^2 - pi*d^2/16`). That is a consistency check on the algebraic expression in the
export, **not** verification that the `.mph` Parameters node matches these values.

## Derived expressions and units

| Column | Expression | Units |
| --- | --- | --- |
| `f_min_um_signed` | Table 1 surface minimum of `f` | µm |
| `sag_um_pos` | `-f_min_um_signed` | µm |
| `min_clearance_um_vs_pillar_base` | `hp_um + f_min_um_signed` with stated `hp_um = 25` | µm |
| `min_clearance_m_vs_pillar_base` | `min_clearance_um_vs_pillar_base * 1e-6` | m |
| `interface_area_m2` | Table 2 value (um²) × `1e-12` | m² |
| `slope_max_dimless` | Table 4 surface maximum of `sqrt(fTx^2+fTy^2)` | 1 |
| `slope_max_angle_from_horizontal_deg` | `atan(slope_max_dimless)` in degrees | deg |

Clearance interpretation assumes the export coordinate convention `z_interface = hp + f`
with `f = 0` on the pinned pillar-top edge (as in the Stage 3 guide). That convention is
**not independently verified** without the `.mph`.

## Re-evaluated checks (with stated reference values)

- **Clearance vs pillar base:** at every exported `Pc` in 0..2000 Pa,
  `min_clearance_um_vs_pillar_base` stays positive (25.0 µm at 0 Pa → ≈19.80 µm at 2000 Pa).
  Conditional on stated `hp = 25 µm` and the `z = hp + f` convention.
- **Contact-line / mean-angle dryout criterion:** **not demonstrated**.
  - Stated/verified formula: `Pc_mean ≈ 2176.56 Pa`.
  - Exported sweep ends at **2000 Pa < Pc_mean**, so the mean-angle endpoint was not reached.
  - Table 4 reports a **surface-maximum** `|grad f|`, not a documented contact-line angle
    measure. At 2000 Pa, `slope_max ≈ 2.238` while `tan(75°) ≈ 3.732` (15° from a vertical wall).
  - No admissibility flags are exported.
- **Mesh convergence:** still **UNKNOWN** (`hmax` is only a stated mesh-control intent).
