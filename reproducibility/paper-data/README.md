# Figure and table data

The tables in this directory retain the precision of the archived simulation summaries. The [verification inputs](../FinFET-archive-verification/inputs/evidence) provide the decks, traces and scorer used by the plotting script.

| Manuscript item | Source |
| --- | --- |
| Figures 1 and 2 | The circuit drawings follow the `ah_finest`, `lif_finest`, `base_finest` and `ah_static` decks in the [Phase 3 cases](../FinFET-archive-verification/inputs/evidence/phase3/REPRODUCTION_PACKAGE/results), with receiver and load devices defined in [blocks.inc](../FinFET-archive-verification/inputs/evidence/phase3/REPRODUCTION_PACKAGE/netlists/blocks.inc). |
| Figure 3 and Table 1 | The [rail breakdown](../FinFET-archive-verification/inputs/evidence/engineering/tables/figure3_rail_breakdown.csv) gives the plotted rail energies. [RESULTS_MASTER.csv](tables/RESULTS_MASTER.csv) contains the underlying rate and energy summaries across study phases. Select phase 3 for the nominal operating points. |
| Figure 4 and Table 2 | The panel source is the sampled AH voltage in the static, nominal AC, 60 °C AC and 85 °C AC cases. [Event counts](../FinFET-archive-verification/physical_counts/event_counts.csv) document the physical pulses and strict timing scores. |
| Figure 5 | The [rate-sweep package](../Besrour-LIF-spike-rate-sweep/) supplies its own data, plotting script and replay instructions. |
| Tables 3 and 4 | The [reviewer examples](../reviewer/) provide replay commands for the resistance and historical integration results. [historical_rescore.csv](tables/historical_rescore.csv) gives the coarse and fine reconstructed AH records. |
| Tables 5 and 6 | [Static sizing](../FinFET-archive-verification/ah_rescue/) and [area estimates](../FinFET-archive-verification/area/) include their calculations and denominators. |
| Supplement Figure S1 and Table S1 | [Convergence points](tables/figure_s1_convergence.csv) give the rate and cycle-energy change relative to each transmitter’s 0.15625 ps run. For Table S1, use the phase 3 `*_slow_dc_0.15625` and `*_slow_step_0.15625` rows with the [plateau rescore](tables/plateau_rescore.csv). |
| Supplement Tables S2 and S3 | [Held-out results](../FinFET-archive-verification/inputs/evidence/engineering/tables/heldout_results.csv) give the measured operating points. [Corner interpolation](tables/matched_rate_interpolation.csv) identifies the two measured endpoints for each interpolated energy. |

The other CSVs cover the low-voltage isolated pair, common calibration grid, independent solver/model and mismatch checks, bias DC gain and transients, device-card parameters, threshold and timing checks, and ring-oscillator cases.

## Regenerate Figures 3 and 4

From this directory, using Python 3 with NumPy and Matplotlib installed, run

```sh
python3 plot_figures_3_and_4.py generated-figures
```

The script uses the archived plotting routines with repository-relative inputs. It reads the stored rail table and the four saved waveforms, and writes `energy.pdf` and `waveforms.pdf` into the requested directory. Matplotlib and font versions can change typography. The manuscript source includes the exact vector PDFs used in the article.

The original numerical records come from the Phase 3 master CSV, the engineering follow-up tables, and the thermal and gating rescores. The convergence CSV selects the nine nominal cases from the master CSV and calculates each percentage as 100 × (value / finest value − 1). The study archives' [license scope and notices](../reviewer/notices/) accompany the reused materials.
