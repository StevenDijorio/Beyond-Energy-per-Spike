# Build the manuscript

Run `latexmk -pdf manuscript.tex` from this directory with a standard TeX Live
or MiKTeX installation. A manual build is `pdflatex manuscript`,
`bibtex manuscript`, followed by two more runs of `pdflatex manuscript`.

The manuscript uses Elsevier's numbered single-column preprint template with
US Letter paper and one-inch margins. The unmodified Elsevier class and
numbered BibTeX style are from the maintainer's elsarticle repository
(https://github.com/STM-Document-Engineering/elsarticle). Their upstream
license notices are retained in each file.

The supplied source also builds with Tectonic 0.16.9 (`tectonic manuscript.tex`).
The class is elsarticle 3.4c (11 January 2025) and the bibliography style is
elsarticle-num 2.1 (revision 272). The exact class and style can also be
retrieved by filename from [maintainer commit 04aee43](https://github.com/STM-Document-Engineering/elsarticle/tree/04aee43a9049051128c5d58b617dcd05e34df8b4).

The source includes six vector figure PDFs. Figure 5 in the main article uses the Besrour LIF spike-rate sweep PDF regenerated from the archived measurements. Build the supplement in the same directory with `tectonic supplement.tex` or `latexmk -pdf supplement.tex`. The energy and convergence figures use the archived rail data. The waveforms use the saved node traces and launch timestamps.

The article retains the nominal comparison in Table 1, the physical and timed event counts in Table 2 and the estimator comparison in Table 4. Table 3 reports three new transients with a 2 MΩ bias resistor and a 2 MΩ feedback resistor. Supplementary Tables S1, S2 and S3 carry the previous manuscript’s Tables 3, 5 and 6. Supplementary Figure S1 carries its convergence figure. Sections S1–S6 cover the deadline, threshold, convergence, variability, corner and ring-oscillator checks.

Section 7 gives the reviewer replay commands. The research-data package provides saved-waveform examples, simulation decks, regeneration instructions and input digests under `reproducibility/`. Its `paper-data/README.md` maps every figure and table to its source. Section 8 records the authors’ contributions, disclosures and funding statement.

Tables 5 and 6 report the static AH receiver sizing comparison and the prelayout transmitter footprints. Section 7 identifies the corresponding data directories.

The `reproducibility/Besrour-LIF-spike-rate-sweep/` directory contains the full-precision and three-significant-figure tables and saved-waveform replays for Figure 5.
