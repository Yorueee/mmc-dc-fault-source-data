# MMC DC fault and arm-current limiting · Source data

These data accompany the 21 December Energies manuscript *Coordinated DC fault and arm current limiting in modular multilevel converters using common mode and differential mode virtual impedances*. The repository includes the deterministic simulation exports, model inputs, and analysis scripts supporting the manuscript.

本仓库对应 12 月 21 日的 Energies 排版稿。下表列出每张图的数据来源。逐信号 CSV 包含故障前 50 ms 至故障后 250 ms 的可用记录。MATLAB 驱动可重新运行仿真并导出全时段 MAT 日志。

## Figure and table index

Case names refer to subdirectories of [simulation](simulation/). The [figure manifest](figure_manifest.json) records the manuscript captions and SHA-256 hashes for the deposited PNG files.

| Figure | Source |
| --- | --- |
| [1](figures/F01_Network_and_current_conventions.png) | System topology in [models](models/) and [physical parameters](locked_parameters.csv). |
| [2](figures/F02_Verified_control_structure.png) | Control wiring in the models and the model block and configuration JSON exports. |
| [3](figures/F03_Control_timing.png) | Case manifests and timing overrides in the [simulation driver](run_manuscript_cases.m). |
| [4](figures/F10_Filtered_virtual_impedances.png) | [Analytical impedance data](source_data/analytical_virtual_impedances.csv) for Equation (17). |
| [5](figures/F11_Differential_resistance_tuning.png) | `CM_only`, `Proposed`, `Proposed_R3`, and `Proposed_R30`; peak values in [results_summary.csv](results_summary.csv). |
| [6](figures/F04_DC_current_and_MOV_energy.png) | `Unlimited`, `VRFCL`, and `Proposed_R30`; the two cases with an `E_MOV.csv` export support the energy panel. |
| [7](figures/F07_AC_arm_and_timing_comparison.png) | `Unlimited`, `VRFCL`, `VRFCL_early`, and `Proposed_R30`; AC and arm-current exports. |
| [8](figures/F08_Branch_ablation.png) | `Unlimited`, `CM_only`, `DM_only_R30`, and `Proposed_R30`; DC, AC, and arm-current exports. |
| [9](figures/F12_Aligned_comparison_and_time_resolution.png) | `Proposed_R30`, `VRFCL_matched_integer`, and `Proposed_R30_fine`; [peak decomposition](peak_decomposition.csv). |
| [10](figures/F05_Voltage_nodes_and_recovery.png) | Converter-terminal and line-side voltage exports `V_converter.csv` and `V_line.csv`. |
| [11](figures/F09_NLM_constraints_and_capacitors.png) | `Proposed_R30`; `WF_Np.csv`, `WF_Nn.csv`, and the per-arm capacitor extrema. |

| Table | Source |
| --- | --- |
| 1 | [Physical parameters](locked_parameters.csv) and [models](models/). |
| 2 | [Case manifests](simulation/) and [simulation driver](run_manuscript_cases.m). |
| 3 | [Peak currents and MOV energy](results_summary.csv). |
| 4 | [Capacitor extrema and sample-weighted clipping metrics](minor_revision_results.json) under `stress`. |
| 5 | [Paired resolution metrics](paired_resolution_metrics.csv) and [percentage comparisons](minor_revision_results.json) under `paired_comparisons`. |
| 6 | Literature comparison based on the studies cited in the manuscript. |

## Data files and units

- `simulation/<case>/<signal>.csv` contains headerless waveform exports at native sample times. The first column is simulation time in seconds. The fault begins at 2 s. Exports cover 1.95–2.25 s, subject to each channel's sample grid. The corresponding manifest records the run settings and signal identifiers. Paths to the model inputs are repository-relative.
- `I_dc`, `Idc`, `I_CB12`, `I_MOV`, and `Ip*/In*` contain currents in amperes. `Iabc1` contains three phase-current columns in A/B/C order. The plotting script converts the native arm-current signs to the manuscript convention.
- `V_converter`, `V_line`, `V_MOV`, and the arm capacitor extrema in `ucp*` and `ucn*` are in volts. `E_MOV` is in joules. `WF_Np` and `WF_Nn` give requested insertion counts in A/B/C order.
- [Common-grid data](source_data/) contain processed plotting data for the 11 figure-generation cases and the analytical impedance curves. Processing uses linear interpolation over the shared time domain. The finer VRFCL comparison is available as native-sample CSV and in the paired metrics.
- The peak-current window is 0–30 ms after fault onset. Reported MOV energy uses the 30 ms endpoint. Capacitor extrema in Table 4 cover 0–250 ms. Clipping uses sample-interval weighting across all six arms from 0.5 to 6 ms. Blank MOV summary fields indicate an unavailable channel.

## Reproduce the analysis

With Python 3.12 and the packages in [requirements.txt](requirements.txt), run `python analyze_minor_results.py` to recalculate the Table 4 and 5 metrics from the deposited waveforms. Run `python build_figure_package.py` to regenerate the plotting outputs. The scripts write outputs in place, so run them in a separate copy to preserve the deposited files. The plotting script also generates an auxiliary common-mode-current figure.

The reported simulations used MATLAB R2022b, Simulink 10.6, and Simscape Electrical 7.8 with compatibility loading for the R2024b models. [Model checksums](model_hashes.json) identify the input files. To rerun the simulations and generate the full-duration MAT logs, use a separate copy of this repository, move its existing `simulation/` directory aside, and run `run_manuscript_cases` in MATLAB from the repository root. Cases that already contain a `COMPLETE.txt` marker are skipped.

## Citation

Cite this repository alongside the manuscript and include the commit identifier for the data version you used.
