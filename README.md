# Effect of Body Posture on Heart Sound Characteristics at the Cardiac Base and Apex: A 2 × 2 Study of Supine and Sitting Positions

Biomedical Signal Processing course project (Topic 4: Analysis of PCG Signals Across Different Body Postures and Sensor Placements)

**Team:** Adam Aberbach, Nariman Elsayed, Renata Horváth

**Report:** [Project Report Paper (PDF)](docs/BSP2026_Project_Report.pdf)

Six participants were recorded sitting and supine at the apex and pulmonic site. This repository contains the 72 original phonocardiograms, filtered audio, sound-pair measurements, and participant-level comparisons.

## Heart-sound results

The analysis estimated S1/S2 pairs in **63 of 65 quality-eligible recordings**. Every participant contributed at least one eligible recording with sound-pair estimates in all four conditions. The table shows medians across the six participant means, with recording repeats averaged within each participant and condition.

| Posture | Site | Recordings with sound estimates | S1/S2 RMS amplitude ratio | Acoustic SNR estimate |
| --- | --- | ---: | ---: | ---: |
| Sitting | Apex | 18 | 2.46 | 25.56 dB |
| Sitting | Pulmonic | 14 | 1.23 | 27.25 dB |
| Supine | Apex | 15 | 2.04 | 23.61 dB |
| Supine | Pulmonic | 16 | 1.20 | 23.51 dB |

- **Placement.** The estimated S1/S2 amplitude ratio was higher at the apex in all six participants when averaged across postures. The paired median apex-minus-pulmonic difference was **+0.91 ratio units** (exact two-sided *p* = .03125, Holm-adjusted *p* = .1875). The acoustic SNR estimate favored each site in three participants.
- **Posture.** Sitting increased estimated acoustic cycle rate by a paired median of **7.17 cycles/min** across sites. At the pulmonic site, the paired median change was **+3.06 dB** for filtered window RMS and **+2.20 dB** for sound-pair RMS. Five of six participants increased for each of these comparisons (unadjusted *p* = .21875 for each).
- **Posture and placement together.** The apex–pulmonic ratio difference increased with sitting in four of six participants. The median interaction was **+0.96 ratio units** (exact *p* = .6875). The SNR interaction also varied across participants. The paired results are exploratory and none of the Holm-adjusted tests reached .05.

![Paired S1/S2 amplitude ratios and estimated acoustic SNR by posture and site](results/key-figures/10-heart-sound-outcomes.png)

[Condition summaries](results/stats_condition_summary.csv) · [Paired effect sizes and exact tests](results/stats_table.csv) · [Mixed-effects sensitivity](results/mixed_effects.csv)

## Recording quality

**Sitting at the apex gave the most consistently usable recordings in this dataset.** It led on passing windows (**72/90, 80.0%**) and eligibility (**18/18**). Supine at the apex had the lowest window pass rate (**56/90, 62.2%**) and 34 windows failed for weak periodicity. Supine at the pulmonic site had the most strong recordings (**13/18** vs. 12/18 at the sitting apex) and tied the sitting apex on passing windows with the 35 Hz lower cutoff.

![Recording quality and eligibility across posture and placement](results/key-figures/09-quality-by-condition.png)

Overall, 254 of 360 overlapping windows passed and 65 of 72 recordings had at least two passes. Sitting at the pulmonic site had the highest condition median SNR estimate, while participant-level SNR contrasts were mixed. The usability results apply to the quality screen and recording setup used. [Condition quality and cutoff counts](results/condition_quality.csv)

## Annotated signal and frequency content

![Filtered example with inferred S1 and S2 peaks, RMS envelope, cycle interval, and SNR background](results/key-figures/07-annotated-pcg.png)

The waveform shows two pairs from the timing-based detector. Shading shows the 80 ms sound intervals and the background interval used for one SNR estimate. S1 and S2 are provisional acoustic labels. The recordings have no synchronized ECG or separate background noise trace. Sensor contact and gain can affect recorded amplitudes. [Methods and limitations](docs/methods-and-citations.md)

![Raw and filtered spectra on the same recorded interval with 25 and 400 Hz cutoffs](results/key-figures/08-filter-band.png)

The **25–400 Hz** band follows Springer's published PCG preprocessing cutoffs (Springer, 2019). Across the 65 eligible recordings, the median **25–100 Hz share was 99.1%** of raw 25–400 Hz power. The median 100–200 Hz share was **0.84%**. The measured high-frequency content was limited and the sensor response was uncalibrated. These WAVs offer a weak basis for evaluating the patent's proposed posture-related change in higher-frequency content (Maile & Siejko, 2011). [Measured band shares](results/frequency_summary.csv) · [Filter source](https://github.com/davidspringer/Springer-Segmentation-Code/blob/853cb535247dbea013798683ac343d9526aed973/getSpringerPCGFeatures.m#L55-L57)

## Data and processing

The four conditions were recorded three times per participant. The **sensor stayed in place between the three repeats within a condition**. The S04 trial blocks are **SupA–SupP–SitP–SitA**, as ordered by the original WAV save timestamps.

The input WAVs are 48 kHz, 16-bit PCM with two sample-identical channels. The filtered outputs are full-length mono WAVs at 4 kHz. In `S##_POSTURE_SITE_r#.wav`, posture is `sup` or `sit`, and the site is `pul` or `apx`. The six S04 apex filenames follow the same `apx` convention.

1. Keep one channel, preserve the digital amplitude scale, resample with polyphase antialias filtering, and apply a zero-phase 25–400 Hz Butterworth band-pass.
2. Screen 8-second windows for envelope autocorrelation, clipping, large transients, and consistency of the candidate cycle rate.
3. Compute RMS and spectral features on **every passing window**. Report the median of those windows for each recording. The example plots retain a display interval with high autocorrelation.
4. In passing windows, use the short and long gaps around recurring peaks to estimate S1 and S2. Take the median across accepted sound pairs within each window, then across those windows within each recording.
5. Average eligible repeats within each participant and condition. Use one paired contrast per participant, two-sided exact sign tests, median paired effects, and Holm adjustment. A separate random-intercept model provides a sensitivity check on S1/S2 ratio and SNR. With six non-tied pairs, the smallest possible unadjusted two-sided *p* is **.03125**.

## Files and reproducibility

| Path | Contents |
| --- | --- |
| [`data/raw/`](data/raw/) | 72 original recordings grouped under S01–S06 |
| [`docs/protocol.md`](docs/protocol.md) | Measurement protocol: design, equipment, sensor placement and session procedure |
| [`data/participants.csv`](data/participants.csv) | Participant sex, age, session start time and recording order |
| [`data/measurement_log.csv`](data/measurement_log.csv) | One row per recording with condition, repeat, block position, duration and notes |
| [`results/filtered/`](results/filtered/) and [`results/figures/`](results/figures/) | Filtered WAVs and individual recording plots |
| [`results/index.html`](results/index.html) | Offline viewer with window metrics and WAV playback |
| [`results/recordings.csv`](results/recordings.csv) and [`results/windows.csv`](results/windows.csv) | Recording medians and window measurements |
| [`results/sound_pairs.csv`](results/sound_pairs.csv) | Candidate peak times and features for each accepted pair within each window |
| [`results/stats_participant_means.csv`](results/stats_participant_means.csv) and [`results/stats_participant_differences.csv`](results/stats_participant_differences.csv) | Participant means and the pairs used in the tests |
| [`results/stats_table.csv`](results/stats_table.csv) and [`results/mixed_effects.csv`](results/mixed_effects.csv) | Paired effect sizes, exact tests, and recording-level sensitivity estimates |
| [`results/key-figures/`](results/key-figures/) | Summary and presentation graphics |
| [`src/`](src/) and [`docs/methods-and-citations.md`](docs/methods-and-citations.md) | Source code, thresholds, formulas, and provenance |

Use Python 3.12 and the packages in [`requirements.txt`](requirements.txt). From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/analyze_pcg.py data/raw results
python src/make_key_figures.py data/raw results
python src/describe_recordings.py results
python src/compare_conditions.py results
python src/run_statistics.py results
python src/make_report_figures.py data/raw results
```

Open `results/index.html` in a browser to inspect an individual file. Window and sound-pair exports can show the same beat in overlapping windows. The statistical analysis uses participant pairs as its sample.

## References
Giordano, N., Rosati, S., & Knaflitz, M. (2021). Automated assessment of the quality of phonocardographic recordings through signal-to-noise ratio for home monitoring applications. *Sensors, 21*(21), Article 7246. <https://doi.org/10.3390/s21217246>

Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics, 6*(2), 65–70. <https://www.jstor.org/stable/4615733>

Hunter, J. D. (2007). Matplotlib: A 2D graphics environment. *Computing in Science & Engineering, 9*(3), 90–95. <https://doi.org/10.1109/MCSE.2007.55>

Jaros, R., Koutny, J., Ladrova, M., & Martinek, R. (2023). Novel phonocardiography system for heartbeat detection from various locations. *Scientific Reports, 13*, Article 14392. <https://doi.org/10.1038/s41598-023-41102-8>

Liu, C., Springer, D., & Clifford, G. D. (2017). Performance of an open-source heart sound segmentation algorithm on eight independent databases. *Physiological Measurement, 38*(8), 1730–1745. <https://doi.org/10.1088/1361-6579/aa6e9f>

Maile, K. R., & Siejko, K. Z. (2011). *Determining a patient's posture from mechanical vibrations of the heart* (U.S. Patent No. 8,012,098). U.S. Patent and Trademark Office. <https://patents.google.com/patent/US8012098B2/en>

NumPy Developers. (n.d.). *NumPy* (Version 2.3.5) [Computer software]. <https://numpy.org/>

OpenAI. (n.d.). *Codex* [Computer software]. <https://openai.com/codex/>

Python Software Foundation. (n.d.). *Python* (Version 3.12) [Computer software]. <https://www.python.org/>

SciPy Developers. (n.d.). *SciPy* (Version 1.18.1) [Computer software]. <https://scipy.org/>

Seabold, S., & Perktold, J. (2010). Statsmodels: Econometric and statistical modeling with Python. In S. van der Walt & J. Millman (Eds.), *Proceedings of the 9th Python in Science Conference* (pp. 92–96). <https://doi.org/10.25080/Majora-92bf1922-011>

Springer, D. (2019). *Logistic regression-HSMM-based heart sound segmentation* (Version 1.0) [Computer software]. PhysioNet. <https://doi.org/10.13026/vnt9-kf93>

Springer, D. B., Tarassenko, L., & Clifford, G. D. (2016). Logistic regression-HSMM-based heart sound segmentation. *IEEE Transactions on Biomedical Engineering, 63*(4), 822–832. <https://doi.org/10.1109/TBME.2015.2475278>

Tang, H., Wang, M., Hu, Y., Guo, B., & Li, T. (2021). Automated signal quality assessment for heart sound signal by novel features and evaluation in open public datasets. *BioMed Research International, 2021*, Article 7565398. <https://doi.org/10.1155/2021/7565398>

Welch, P. D. (1967). The use of fast Fourier transform for the estimation of power spectra: A method based on time averaging over short, modified periodograms. *IEEE Transactions on Audio and Electroacoustics, 15*(2), 70–73. <https://doi.org/10.1109/TAU.1967.1161901>

OpenAI Codex assisted with the code, figures, and documentation. The methods page maps the references to the implementation and gives the software versions. [Processing and citations](docs/methods-and-citations.md)
