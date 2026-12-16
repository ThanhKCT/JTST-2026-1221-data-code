# Pareto solutions and MATLAB code – JTST-2026-1221

Supplementary material for the paper

> Đỗ Quang Thành, Vũ Hữu Trường, Lê Thanh Cường. *Tối ưu hai mục tiêu bê tông – cốt thép cho hệ kết cấu bên trên cầu tàu dựa trên mặt Pareto chính xác*. Journal of Transportation Science and Technology (JTST), manuscript JTST-2026-1221, revision 2.

## Contents

| Path | Content |
|---|---|
| `pareto/true_pareto_v2.csv` | The 17 designs of the exact Pareto front: variable indices (i1–i4) and values h_DN, h_DD, h_DCT, t_BMC (m); f1 = concrete volume (m³); f2 = reinforcement mass (t); utilisation ratio of every constraint (≤ 1 = satisfied; `ratio_acrc_mm` is the crack width in mm, limit 0.10 mm); indicative cost (VND). |
| `code/algorithms/` | Optimisation algorithms used in the comparison: `mosfoa_lut` (E-MOSFOA with/without the DE step, B-MOSFOA), `nsga2_lut` (NSGA-II with penalty), `nsga2cd_lut` (NSGA-II with constrained domination), `MOSFOA_core/` (archive and grid routines of the published MOSFOA code), `compare_algorithms_v2` (budgets, 30 independent runs, HV/IGD) and `stats_compare_v2` (Wilcoxon rank-sum test with Holm correction). |
| `code/design/` | Reinforcement design and checks to TCVN 5574:2018 for one design from its FEM internal forces: `design_v2`, `rc_flex_design_v2` (flexure with crack-width control ≤ 0.10 mm), `wood_armer` (slab moments), `slab_in_beam_mask`; `config_v2` (materials, limits, design variables); `idx2dims_v2`, `design_index_list_v2` (encoding of the 16 × 13 × 20 × 6 = 24,960 designs). |

## Notes

- Requirements: MATLAB R2021b or later (Statistics Toolbox for the Wilcoxon test).
- The algorithms evaluate a design by looking it up in a table of pre-computed results (`L`, see `compare_algorithms_v2`); the design routines take the FEM internal forces of one design as input.
- The SAP2000 model of the berth, its FEM results and the load-combination definitions are not included, because they belong to the project design documents. The code therefore documents the method but cannot reproduce the full enumeration without them.
- Units: m, m³, t, kN, kN·m, mm.

## Contact

Đỗ Quang Thành, Vietnam Maritime University.
