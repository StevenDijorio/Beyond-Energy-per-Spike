Table 2 and Section 4.2 waveform replay
=====================================

Run “python3 replay_counts.py” with Python 3.11+ and NumPy. It reads included
waveforms in ../inputs, writes event_counts.csv next to the script, and works
offline. Use --output PATH to write elsewhere. The original full revision ZIP
can also be supplied using --archive PATH.

Source archive
  FinFET_Revision_Context.zip
Archive SHA-256
  241c9342b278d053c8c5391b1f21b156728ac7471c0f74c2601a98d705cb80ec
Waveform members
  evidence/phase3/REPRODUCTION_PACKAGE/results/<case>/trace.xor
Table 2 case mapping
  evidence/engineering/summarize.py, archived_points()
Archived count tables
  evidence/engineering/tables/table2_archived_rescore.csv
  evidence/followup/thermal_contract_scoring.csv
  evidence/followup/scoring_one_factor.csv

The program imports the original pulse detector and pairing routines from
the verified archive. For all seven decoded waveforms it verifies SHA-256,
column order, row count, finite values, increasing times, final timestamp
(25 ns), and simulator completion in the saved log.

Count definitions
-----------------

Table 2 uses [5, 24.75) ns. For physical counts, the signal's own rising
crossing must fall in that interval, the pulse must have at least 4 ps
above its high threshold, and a 20% rearm must occur on the saved trace.
The physical count uses no launch-time test. Output pulses are scored on
v(rxout), and load pulses on VDD_load - v(sinkout). Both high thresholds
are 80% except in the 60 °C receiver-only threshold test at 70%.

In the accepted count, launches cross 20% of the TX rail after 5% rearm.
A unique RX crossing must occur 0–100 ps after the launch, must stay high
for 4 ps and rearm by the next launch or the end of the trace. The load is
scored separately against the same TX launches. Table 2's last column
counts successful load matches among the receiver-accepted launches. Its
denominator vanishes at 85 °C and in the 70% RX test. The CSV records the
zero numerator and denominator and the undefined fraction separately. It
also reports load matches for all launches and the raw physical load count.

The signed-lag diagnostic associates a unique physical pulse within ±100 ps
of each selected TX launch to measure early/late timing. The canonical
acceptance score continues to use 0–100 ps. Lags use linear crossing
interpolation on each trace's recorded adaptive time grid. The “entire
saved trace” column counts qualifying physical RX rises over all saved
samples, including startup, and uses a different time span from Table 2.

For Section 4.2 the script rescores the same ah_thermal_60 waveform at
70% with the Table 2 endpoint. It also checks the 80% and 70% settings
against Supplement S2's factorial archive, which uses a 24 ns endpoint.
Both windows reproduce 14 physical RX pulses at either threshold. At 80%
all 14 RX crossings follow the launch. At 70% all precede it.
