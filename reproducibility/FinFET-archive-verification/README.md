# Archived pulse, energy and area measurements

[Verification report](Archive-verification.pdf) · [AH sizing results](ah_rescue/ah_3sf.csv) · [Corner event counts](physical_counts/event_counts.csv) · [Area estimates](area/footprint.csv)

Run these commands from this directory with Python 3.11+ and NumPy. The scripts read the included adaptive waveforms and netlists and regenerate the CSVs in their respective subdirectories. Each script accepts `--output` to write results elsewhere. For AH the destination is a directory. For event counts and area it is a CSV filename.

```sh
python3 ah_rescue/replay_ah.py
python3 physical_counts/replay_counts.py
python3 area/calculate_area.py
```

The sizing replay checks seven waveforms, including the original and finer P1/N48 traces. The corner replay checks seven waveforms and additional threshold/window combinations on the 60 °C trace. Each verifies the decoded waveform hash, simulator completion and final timestamp. The area calculation reads the fin counts, receiver stages and capacitor values from the netlists.

The `inputs/` directory contains the saved simulator output, tables, netlists and original scorer modules used by these three commands. [Input checksums](inputs/SHA256SUMS) cover the original bytes. From `inputs/`, run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. The [frozen comparison protocol](inputs/evidence/engineering/FROZEN_PROTOCOL.md) describes the original experiment. Source notices accompany the [replay examples](../reviewer/notices/).

- [Static AH sizing and energy method](ah_rescue/README.txt)
- [Physical and launch-window scoring method](physical_counts/README.txt)
- [Prelayout arithmetic, boundaries and external sources](area/area_method.txt)
