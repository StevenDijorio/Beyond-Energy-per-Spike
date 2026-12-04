Axon-Hillock static receiver rescue
===================================

The 27 °C, 100 nA archived transients used the nominal 0.125 fF AH circuit
with 0.61 V supplies and a 0.025 fF wire. Screens change the fin count
of the first NMOS in the static input inverter. The first PMOS stays at
one fin and the restoration inverter stays at P2/N1.

                                    Accepted     Accepted GHz   fJ/cycle
P1/N3, original Table 1 default       0/15           —             —
P1/N3, S4 screening control           0/14           —             —
P1/N12, screening                    17/17          0.917         3.30
P1/N24, screening                    24/24          1.27          3.43
P1/N48, screening                    33/33          1.78          3.60
P1/N48, independent finer run        33/33          1.78          3.60
Original 1 MΩ AC AH                  14/14          0.737         9.66

ah_full.csv preserves the final archived decimal strings for sourced
metrics. ah_3sf.csv reports three significant figures. Blank entries mark
undefined quantities. Work totals and TX launch rate are still defined at
zero accepts. The default static waveform peaks at 0.21918028576841367 V,
below the 0.488 V RX high threshold. Its launch rate is 0.7500953931118618
GHz and its total work in the original fixed window is 45.616296142227135 fJ.

The original window is [5, 24.75) ns. The S4 engineering window is [5, 24)
ns. Applying the latter window to the default trace drops its TX launch
at 24.610909842511603 ns and yields 0/14. Screening uses a 0.3125 ps maximum
step. The N48 confirmation and nominal AC reference use 0.15625 ps. The
frozen selection ranked clean complete acceptance first, then more accepts,
fewer unmatched crossings and fewer first-stage fins. Refer to the archived
FROZEN_PROTOCOL.md and summarize.py. Only N48 was selected for a finer
confirmation. All three clean direct variants exceed the original nominal
0.45–0.85 GHz rate band. N48 fine runs at 1.7815265644683875 GHz, versus
0.7374596580440662 GHz for the original AC AH, a ratio of 2.415761384417226.
This demonstrates restoration of acceptance at a different linked firing rate.

N12 and N24 each have a complete case.cir, wave format, lossless 12-column
trace.xor, log and status in the engineering package. TX, RX and load current
samples are present, as are the published rate and energy fields. Relative
to the engineering folder, the two waveform directories are
runs/ah_static_direct_12 and runs/ah_static_direct_24. The final table is
tables/receivers_final.csv. Its results match tables/all_transient_results.csv.
The earlier receiver_screen.csv differs in some last-place floating-point
digits from the final table. The recovered values agree at manuscript precision.

The physical RX pulse count in each N48 run is 34. A TX launch before the
5 ns left edge produces an RX pulse inside the observation window. In the
fine run this launch is at 4.992775945078054 ns and its RX crossing is at
5.013155457134385 ns. The 33/33 score selects launches by TX crossing
time. There are zero unmatched or unqualified RX crossings in these runs.

Run python3 replay_ah.py with NumPy installed. The repository includes the original selection table and scoring code in
../inputs/evidence/engineering and the nominal cases in
../inputs/evidence/phase3/REPRODUCTION_PACKAGE. The --engineering and
--phase3 options can select alternative archive roots. The original scorer
selects launches, qualifies the RX waveform and interpolates native-grid
crossings to integrate signed rail energy over full accepted cycles.
The script checks SHA-256 on each decoded waveform, log completion and
final timestamps, then compares the replay with archived values.
Paths in provenance.json are relative to the inputs directory.
