# Replay the FinFET neuron energy measurements

Open a terminal in this directory. The replay commands use the included waveforms and work offline with Python 3 and NumPy. If NumPy is needed, use Python 3.11–3.13 in a virtual environment and run `python3 -m pip install numpy==2.3.5`. Debian 13's `python3-numpy` also works.

| Manuscript row | Replay from saved samples | Regenerate and score a new transient |
| --- | --- | --- |
| Table 4 · reconstructed Axon-Hillock | `python3 replay.py table4` | `python3 regenerate.py table4` |
| Table 1 · primary AC-linked Besrour LIF | `python3 replay.py table1` | `python3 regenerate.py table1` |
| Table 3 · 2 MΩ AH, LIF and conventional encoder | `python3 replay_table3.py` (all three) | `python3 regenerate.py ah_2meg`, `python3 regenerate.py lif_2meg` or `python3 regenerate.py base_2meg` (one transient per command) |

Replay compares each calculated value to the corresponding reference value in the table’s expected-value record **after** scoring. PASS means the independently calculated value agrees at the precision specified in the reference file. The final manuscript rounds results to three significant figures. A mismatch or an incomplete transient returns a nonzero exit status. The 8.7791 aJ/spike comparison reads a row of the earlier public sweep and is labelled as a lookup.

## Table 4 · three gated estimates on one coarse reconstruction

The archived six-column ngspice waveform in `data/table4/trace.txt.gz` has 545 samples and 61 detected AH pulses. Power is the negative product of the saved supply voltage and current. A pulse starts at the first sample above 20% of the supply and closes at the first sample below 5%. The first sample of this trace is already high. All 61 gates close. Each entry below sums rail work over those 61 pulses and divides by 61.

| Gated estimate | Energy (aJ/spike) | Integration rule |
| --- | ---: | --- |
| Historical fixed-first-interval sum | 8.73 | Multiply every included sample power by the first interval (0.4 ps). Include both the opening and closing sample. |
| Same included samples with local intervals | 764 | Keep exactly those sample indices and multiply each power by the interval to its next sample. These left rectangles isolate the change in time weighting. |
| Threshold-clipped trapezoidal integration | 373 | Integrate piecewise-linear power on the adaptive time grid between interpolated 20% rising and 5% falling crossings. For the initially high pulse, start at the first saved sample. |

The ratio 42.7× compares the third row to the first and combines changes in interval weighting, quadrature and endpoint treatment. The isolated weighting change between the first and second rows gives 87.5×. The [saved replay output](table4-replay.log) records the values before manuscript rounding and the reference checks.

**Additional archive control.** Each left rectangle in the second row covers a full sample cell from `t[i]` to `t[i+1]`. Applying trapezoids to those identical cells gives 600.651587 aJ/spike. Comparing 763.971768 to 600.651587 aJ/spike changes quadrature alone. Integrating the same piecewise-linear power between the interpolated threshold crossings gives 372.521693 aJ/spike, which isolates the effect of moving the endpoints. For a gate with inclusive sample indices `first` and `last`, the full-cell span is `[t[first], t[last+1]]`. All 61 closing samples have a following sample. The highest index required is 542 in a zero-based trace ending at 544.

**Separate public and settled results.** The earlier public voltage-sweep table records 8.7791 aJ/spike for 0.61 V and 0.125 fF. Its original raw trace and effective runtime were unavailable. The replay reads that published value from `data/table4/archived_sweep.txt`. The 42.7× factor applies only to the coarse reconstructed trace above. The two settled-cycle entries integrate the entire interval between completed pulse rises after 5 ns, including interspike rail work. The coarse trace gives 2.25 fJ/cycle over 46 intervals at 3.20 GHz; the separate fine trace gives 2.86 fJ/cycle over 10 intervals at 0.730 GHz. The command recalculates the coarse settled entry. Both archived settled summaries are in [historical_rescore.csv](../paper-data/tables/historical_rescore.csv).

The unmodified `data/table4/ah.cir` sets the supply to 0.61 V, the stimulus to 100 nA and the feedback capacitor to 0.125 fF by control-block overrides. The run was at 27 °C. Its transient statement is `tran 0.04n 20n UIC`, with no explicit maximum-step argument. The literal control lines include `set method = gear`, `set maxstep = 0.01n`, `set gmin = 1e-15`, iteration settings of 1000, and `set numdgt=17`. Treat these as deck text. The observed first and maximum spacings are 0.4 and 40 ps. `data/table4/spice.log` is the archived simulator transcript.

## Table 1 · accepted launches and rail work

`data/table1/trace.xor` is the lossless binary64 waveform. `trace.format.json` records its shape (160,010 × 9), column names and the SHA-256 digest of the decoded little-endian samples. `case.json` supplies the case metadata and rail voltages. The nine columns are time, transmitter, receiver, membrane and load-inverter voltages, and the transmitter, receiver, load and sense-source currents. The energy calculation uses the three metered supply currents.

`scorer.py` contains the manuscript's pulse extraction and chronological pairing routines. Interpolated TX launches cross 20% of the rail after 5% rearm. A receiver crossing must reach 80% within 0–100 ps, remain high for at least 4 ps, and rearm to 20% by the next launch or trace end. The scorer accounts for carry-in, ambiguous, unmatched and incomplete events. Accepted rate is the reciprocal mean interval between accepted **receiver crossings**. Energy endpoints are **transmitter launches**.

For the fully qualified train, integrate each rail's signed power (−VI) on the adaptive grid from the first to the last selected launch. Integrate linearly at both endpoints. The cycle sum covers 13 intervals for 14 accepted launches. The separate fixed-window calculation spans 5–24.75 ns and divides by 14 accepts. Both intervals include transmitter, receiver bias and modeled load-inverter supply work. The replay prints each rail's work and the denominators.

`data/table1/case.cir` is the exact `lif_finest` deck. The primary tuning uses 0.555 fF on the membrane, 0.20 fF on the TX output, 0.025 fF wire, 1 fF coupling, 1 MΩ bias and feedback resistors, and 0.10 fF at the receiver output. All three rails are 0.61 V. The stimulus is 100 nA at 27 °C. The deck uses `tran 0.04n 25n 0 0.15625p UIC`, trapezoidal integration, RELTOL 1e−5, ABSTOL 1e−14 A, VNTOL 1e−8 V and 16 output digits. `blocks.inc` contains the inverter cells and `spice.log` is the archived transcript.

## Table 3 · higher-resistance AC receiver

Each new deck changes only the values of the feedback resistor and gate bias resistor in its corresponding archived nominal finest-step AC deck. Both are 2 MΩ; the divider ratio, 1 fF coupling capacitance, transistor sizes, rails, stimulus, scoring rule, transient settings and 0.15625 ps maximum step are retained. The decks share `data/table1/blocks.inc`. Run identifiers, parent-deck hashes and waveform hashes appear in `data/table3/provenance.csv`. Each run directory includes the exact input deck, case metadata, simulator log and losslessly encoded nine-column waveform. `data/table3/expected.json` records the four printed fields of each manuscript row.

`python3 replay_table3.py` verifies all three. To check one row, use `python3 replay_table3.py --case lif_2meg`. Supply `--trace PATH` with a case name to score a fresh ngspice text waveform. The replay scores receiver accepts, computes rate from accepted receiver crossings and integrates the same three supplies between the first and last fully qualified launches. It computes receiver power independently over the fixed 5–24.75 ns window. Linked energy is the three-rail cycle integral divided by 13. Each row prints its manuscript value, observed value, unit and check outcome. Use the regeneration commands above in the pinned simulator environment described below.

## Preparing ngspice for a fresh run

Use Debian 13 amd64 with the archived ngspice **44.2+ds-1**, BSIM-CMG **111.2.1**, OSDI **0.3** and the archived ASAP7 TT SLVT parameter card. The ignored card token `version=107` is distinct from the loaded implementation. On Debian 13 amd64, the following one-time setup downloads and verifies the simulator package and installs its system dependencies.

```sh
curl -fL -o ngspice_44.2+ds-1_amd64.deb 'https://deb.debian.org/debian/pool/main/n/ngspice/ngspice_44.2+ds-1_amd64.deb'
echo '4d76721dd91416055b1088cfc58626d4db47b91afda7c73258c0968ba6e4d24e  ngspice_44.2+ds-1_amd64.deb' | sha256sum -c -
sudo apt install ./ngspice_44.2+ds-1_amd64.deb python3-numpy ca-certificates
```

Each regeneration command checks the executable digest, fetches and verifies the model and card, stages the unchanged deck and runs `ngspice -b -n` with `OMP_THREAD_LIMIT=1` and an empty site startup directory, as in the archived run without `spinit`. It checks the log and scores the new `trace.txt` only after testing the stop time, shape, finiteness and monotonicity. Each invocation creates a new directory beneath `regenerated/` in the current working directory. The new log and trace are retained even when a metric disagrees.

For an extracted simulator set `NG44` to its executable path. For offline regeneration, set `FINFET_CARD` and `FINFET_OSDI` to local files with the following digests. A fresh run stages the AH card and object beside `ah.cir` as `card.sp` and `device.osdi`. For LIF it stages `results/lif_finest/case.cir`, `netlists/blocks.inc`, `models/card111.sp` and `models/bsimcmg111_osdi03.osdi` with the deck's original relative paths.

### Reproducing the coarse adaptive grid under emulation

In an amd64 Debian 13 container on an Arm host, the default emulation yielded 555 samples and 60 spikes. The same executable, deck, card and model under QEMU 10.0.13 with the **Haswell-noTSX** CPU profile yielded the original 545 samples and 61 spikes. Its AH text waveform was byte-identical to the uncompressed saved trace (SHA-256 `522e5d04c8defa9f03ac1b665cc8eca9537f6f8a7edc3cd87d9d10e0639c64d2`). With the same QEMU version and processor profile, disabling only the fused multiply-add (FMA) feature reproduced the 60-spike outcome. On that 60-pulse reconstruction the historical fixed-first-interval sum gave 8.8816690 aJ/spike and the threshold-clipped trapezoids gave 367.4917827 aJ/spike (41.3764×). This ratio also combines the time weighting, quadrature and endpoint changes within one trace. The original study's effective runtime remains unknown.

To use the tested CPU profile in an amd64 Debian 13 container on Arm Linux, stage the host-architecture emulator once. The container must already have the amd64 ngspice installation described above.

```sh
curl -fL -o qemu-user_arm64.deb 'https://deb.debian.org/debian/pool/main/q/qemu/qemu-user_10.0.13+ds-0+deb13u1_arm64.deb'
echo 'c73711af02b97cd5e2667e735d9c06890c57165517110ca4e646c95a7083158d  qemu-user_arm64.deb' | sha256sum -c -
dpkg-deb -x qemu-user_arm64.deb qemu-runtime
export FINFET_QEMU="$PWD/qemu-runtime/usr/bin/qemu-x86_64"
```

With this variable set, the regeneration commands run the pinned ngspice through `qemu-x86_64 -cpu Haswell-noTSX`. The tested Debian package version is `1:10.0.13+ds-0+deb13u1`. Native amd64 systems can run the simulator directly. On other runtimes, the commands retain and report any numerical difference.

## Exact upstream inputs and access

| Input | Retrieval and SHA-256 |
| --- | --- |
| ngspice 44.2 Debian executable | Extract `usr/bin/ngspice` from the verified package above with `dpkg-deb -x`. Executable SHA-256 `5854f6506e3e54e0553b687401a5d82aec82229c2c28a93b7eb37b6e079dda84`. |
| BSIM-CMG 111.2.1, OSDI 0.3, Linux x86-64 | Retrieve [VA-Models v2.2 Linux OSDI release asset](https://github.com/dwarning/VA-Models/releases/download/v2.2/VA-Models-osdilibs.tar.gz), release commit `02658245df10f5941255740c18571847376a4662`. Extract `osdilibs/bsimcmg.osdi` using `tar -xzf VA-Models-osdilibs.tar.gz osdilibs/bsimcmg.osdi`. Archive digest `79b4f34ee931bd64cffb7f0be46c48d331988981f6f20b783f9ee75ecac42487`. Object digest `58a7f8b2e8746f26531b23529e60f7a6ed4181dc5a4e3f92f7fd0f0a5a296d35`. |
| ASAP7 TT SLVT parameters | Download the [exact netlist-ready card](https://raw.githubusercontent.com/INQUIRELAB/7nm-FinFet-Spiking-Neuron-Simulations/66ecfa3d8e56d9f8898f43be8fcdab157927e43b/SimulationModeling/asap7_TT_slvt.sp) as raw bytes. Digest `b7cabd3ff4d7439bc5716d93a0f5aea8e0a75f3a8430db3ef85c35ca0440625a`. All five decks use the same bytes. The [ASAP7 r1p7 model tree](https://github.com/The-OpenROAD-Project/asap7_pdk_r1p7/tree/58d72c9d291e186a77468586ab0c43d8a21eda6a/models/hspice) gives the PDK lineage. |
| INQUIRE Lab schematics and earlier result | At [commit 66ecfa3](https://github.com/INQUIRELAB/7nm-FinFet-Spiking-Neuron-Simulations/tree/66ecfa3d8e56d9f8898f43be8fcdab157927e43b), retrieve `SimulationModeling/DannevilleOptimal.sch`, `SimulationModeling/BesrourOptimal.sch` and the `SimulationModeling/FinFet Technology/` symbols for the circuit sources. The [voltage sweep](https://raw.githubusercontent.com/INQUIRELAB/7nm-FinFet-Spiking-Neuron-Simulations/66ecfa3d8e56d9f8898f43be8fcdab157927e43b/danneville%20optimal/dannevilleoptimal.txt) is the source of `archived_sweep.txt`. |

This directory contains the study-generated decks, cell definitions, logs, waveforms and scoring routines for the archived examples. `provenance.csv` maps them to exact files and checksums in the authors' revision context. The public schematic snapshot predates these study-generated files. The simulator and model inputs in the table above are retrieved separately. The [component notices](notices/) and [license scope](notices/LICENSE) identify the terms for covered INQUIRE Lab software and research materials and for third-party components.
