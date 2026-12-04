# Beyond Energy per Spike

**Numerical Convergence and Receiver-Aware Benchmarking of 7 nm FinFET Spiking Neurons**

Steven Di Jorio, Abiel Berhanu, Sarah Sharif, and Yaser Banad · The University of Oklahoma

**Author preprint · Not yet peer reviewed**

**[Read the preprint (PDF)](paper/Beyond-Energy-per-Spike.pdf)** · [Supplement (PDF)](paper/Supplement.pdf) · [Editable LaTeX source (ZIP)](paper/LaTeX-source.zip)

<a href="paper/Beyond-Energy-per-Spike.pdf"><img src="site/pages/01.png" alt="First page of Beyond Energy per Spike. Read the complete manuscript." width="600"></a>

## Reproduce the results

At 100 nA, the AC-coupled Besrour LIF link used 9.02 fJ per accepted cycle at 0.736 GHz. The static link used 2.74 fJ at 0.740 GHz. At 2 nA, each 100 ns trace contains two accepted launches. The single complete interval used 298 fJ for AC at 18.4 MHz and 28.5 fJ for static at 18.5 MHz. The multi-cycle sweep points show how per-cycle cost changes with firing rate.

| Material | Contents |
| --- | --- |
| [Manuscript and supplement source](manuscript/) | LaTeX, bibliography, Elsevier class and style, and six vector figures |
| [Figure and table data](reproducibility/paper-data/README.md) | Source data for the main and supplementary results, including the nominal comparisons and archived convergence results |
| [Saved-waveform examples](reproducibility/reviewer/README.md) | Commands for the nominal LIF, two-resistor sensitivity and reconstructed AH energy measurements |
| [LIF spike-rate sweep](reproducibility/Besrour-LIF-spike-rate-sweep/replay/README.txt) | All 24 traces, decks and logs; the deterministic scorer; three-significant-figure and full-precision tables; and the Figure 5 plot script |
| [Static sizing, corners and area](reproducibility/FinFET-archive-verification/README.md) | Archived inputs and replay commands for physical and timed counts, static AH sizing, and prelayout estimates |

For a first offline check, run the following from the repository root with Python and NumPy installed.

```sh
cd reproducibility/reviewer
python3 replay.py table1
```

The expected nominal AC-linked LIF result is 14 accepted launches and 13 complete intervals. The replay retains the numerical precision of the archive. Each replay directory documents its environment and exact inputs.

## Read or host the manuscript

Open `index.html` from the extracted folder to browse all 15 manuscript pages offline. Selecting a page image opens that page in the original, searchable PDF. The five-page supplement has its own PDF.

For GitHub Pages, place the contents of this folder at the repository root. In **Settings → Pages**, choose **Deploy from a branch**, select the branch containing the files and **/(root)**, then save. The reader is static and all reader assets are local. [GitHub Pages setup](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site)

## Attribution and publication status

The [citation file](CITATION.cff) records the manuscript title and author order. The supplied document is a manuscript revision. Section 7 describes the data and replay scripts. Section 8 gives the CRediT roles, funding and competing-interest declarations. Correspondence about the manuscript should be directed to Yaser Banad (bana@ou.edu). Original component notices and pinned retrieval instructions accompany the [replay examples](reproducibility/reviewer/notices/) and the [sweep](reproducibility/Besrour-LIF-spike-rate-sweep/replay/notices/).
