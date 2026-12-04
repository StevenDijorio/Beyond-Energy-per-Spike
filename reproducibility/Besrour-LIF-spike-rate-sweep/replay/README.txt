Besrour LIF spike-rate sweep
===========================

The primary experiment changes the DC current in the manuscript's Table 1
lif_finest (AC) and lif_static decks. The 0.555 fF membrane, 0.20 fF TX
output, 0.025 fF wire, 0.10 fF RX output and metered TX, RX and load rails
are fixed. The AC receiver uses a 1 fF coupling capacitor and 1 MΩ bias
and feedback resistors. The static receiver uses the shared P1/N3 input
inverter and P2/N1 restoration inverter. Each case starts independently
from the archived UIC condition at 27 °C. All three supplies are 0.61 V.

The 25 ns runs use 100, 75, 50, 35, 25, 15, 10, 5, 2 and 0 nA. Separate
100 ns runs at 5 and 2 nA resolve sparse events. The only additional deck
edit in these four runs is the stop time. Every template uses trapezoidal
integration, RELTOL 1e-5, ABSTOL 1e-14 A and VNTOL 1e-8 V. The manuscript
uses maximum steps of 0.15625 ps for AC and 0.3125 ps for static. Each is
held constant over current and duration. The pinned Debian 13 amd64
ngspice 44.2+ds-1 executable loads the archived BSIM-CMG 111.2.1 OSDI 0.3
object and the ASAP7 TT SLVT card. The explicit emulated CPU profile is
Haswell-noTSX, QEMU 10.0.13, single OMP thread, no site startup file.

Measured result and figure caption
----------------------------------

The fresh 100 nA waveforms match the archived decoded binary64 samples for
both links. AC used 9.02 fJ/cycle at 0.736 GHz and static used 2.74 fJ/cycle
at 0.740 GHz. Each 25 ns trace at 5 or 2 nA had one accepted launch.
At 5 nA the 100 ns traces yielded four complete intervals per link. At
2 nA each 100 ns trace contained two accepted launches and one complete
interval. The observed AC interval cost 298 fJ at 18.4 MHz, and the static
interval cost 28.5 fJ at 18.5 MHz. Estimating cycle-to-cycle variation at
2 nA would require additional complete intervals.
The AC receiver rail alone used 269.93 fJ/cycle, compared with 270.17 fJ
from the measured idle power divided by its accepted rate. Both links
accepted every observed positive-current launch. At zero input both were
silent in the scoring window. Their RX rails drew 4.97814 µW (AC) and
0.00433568 µW (static).

Figure. Energy per accepted spike in the 0.555 fF Besrour LIF with either a
1 MΩ AC-coupled receiver or a static two-inverter receiver. Each point uses
that link's measured interval rate. Panel (a) gives complete launch-cycle
energy. Panel (b) gives work over the fixed observation window per accepted
spike. Both integrate the TX, RX and load rails. The dashed line gives the
AC receiver's idle power divided by accepted rate. Filled and open symbols
denote simulations ending at 25 and 100 ns, respectively. Panel (c) shows
accepted/launch counts at each tested current and duration and identifies
the single-interval 2 nA estimates from the 100 ns traces. A single
accepted launch supplies no interval for the horizontal axis.

Working with these files
------------------------

The parent folder contains the vector PDF and PNG figure plus measurements.
sweep_full.csv and sweep_3sf.csv hold all primary runs. sweep_extended_full.csv
and sweep_extended_3sf.csv hold the 100 ns runs. Each set also has an events
CSV (one row per selected launch) and a text file printing the two precisions.
The run field in each CSV points to the case folder under replay/. Each case
contains the executed netlist, original simulator log, verification metadata
and the losslessly compressed wrdata samples. provenance.json identifies the
source filenames and archive members, their checksums and the archived nominal
and idle reference values. Input notices are in notices/.

Re-score existing traces and regenerate the figure
-------------------------------------------------

From this replay directory, use Python 3.11+ with NumPy and Matplotlib.

    python3 summarize_sweep.py
    python3 summarize_sweep.py --currents 5 2 --stop-ns 100 --prefix sweep_extended
    python3 plot_sweep.py

The summarizer uses the adjacent original scorer.py. It reads each log again,
checks successful completion, validates the deck/log and decoded binary64
waveform checksums, and recomputes all events and signed rail integrals.
Each decoded trace contains time, v(tx), v(rxout), v(mem), v(sinkout),
i(Vtx), i(Vrx), i(Vsink) and i(Vsense), in seconds, volts and amperes.
To inspect one waveform from this directory:

    from run_sweep import read_case, case_dir
    metadata, samples = read_case(case_dir("ac", 10, 25))

Fresh transients
----------------

Use Docker with Linux amd64 container support and Bash. To preserve the
delivered runs, copy this directory to a new folder, excluding runs/.
From inside that copy, execute the following. The model fetcher obtains the
pinned ASAP7 TT SLVT card and BSIM-CMG OSDI release object and verifies both
SHA-256 digests before use. An offline run can supply the exact card and model
files through FINFET_CARD and FINFET_OSDI. A unique container name
allows simultaneous copies. Installation verifies both Debian packages.

    python3 fetch_models.py
    bash setup_toolchain.sh "$PWD" lif-sweep-replay
    python3 run_sweep.py --container lif-sweep-replay
    python3 run_sweep.py --container lif-sweep-replay --currents 5 2 --stop-ns 100

Completed cases in the working directory are verified and reused. Add
--jobs N to adjust parallelism. The runner retains each simulator log and
requires a zero return code, ngspice-44.2's normal completion message, a
matching row count, monotone finite samples and the requested final timestamp.
It rejects logs reporting an abort, a fatal error or 'timestep too small'.
The original initialization and model-card warnings are retained in the logs.

Reading the measurements
------------------------

Launch selection covers [5 ns, t_stop - 0.25 ns). The scorer interpolates TX
20% crossings with 5% rearm and RX 80% crossings. Acceptance requires a
unique response within 0–100 ps, at least 4 ps high and 20% rearm by the next
launch or trace end. The raw physical RX count uses rearmed pulses at least
4 ps high, selected by RX rising time independently of launch pairing. Each
interval rate is the reciprocal mean separation of its corresponding rising
crossings. It is undefined for fewer than two such crossings. The separate
count-per-window fields remain meaningful for zero or one event.

For every rail, E_cycle integrates signed -VI between first and last accepted
TX launches on a fully accepted, defect-free train, then divides by N-1.
E_fixed integrates the whole fixed window (19.75 ns or 94.75 ns) and divides
by the number of accepts. A single accept defines E_fixed. Zero accepts
leave both energy-per-event metrics undefined. The absolute fixed-window
rail work and P_rx stay defined. Blank numeric CSV cells mark undefined
quantities. The analytical reference uses the 25 ns AC zero-stimulus RX
rail power, including the biased inverter, divided by the row's measured
accepted rate (µW/GHz = fJ). It is a comparison curve for both series.

contract_status describes the pulse rule. nominal_screen_pass also requires
at least eight launches and 0.45–0.85 GHz. A clean lower-rate train can have
nominal_screen_pass=0. Scores describe the observed windows. Zero launches
in a finite trace, by itself, does not establish a DC cutoff current.
