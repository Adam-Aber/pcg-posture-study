# PCG posture and sensor placement

BSP Project 4 investigates how posture and sensor placement affect phonocardiography (PCG), the recording of heart sounds. The study compares **supine and sitting** at the **pulmonic site and apex** in the same participants. This repository contains the original recordings, filtered signals, quality review, and within-participant comparisons for the six-participant pilot.

## What the pilot shows

- **38 strong candidates** had four or five passing windows. **27 recordings** had two or three passing windows, and **7 recordings** had zero or one and should be reviewed first.
- The **25–400 Hz band-pass** makes recurring heart sounds easier to distinguish in many recordings. A median of 83% of the raw AC power fell below 25 Hz. That band can contain both motion artifact and cardiac content.
- **Clipping** occurred in `S04_sit_pul_r1` between 1.03 and 2.43 s, `S04_sit_pul_r2` around 13.48 s, and `S06_sit_apx_r1` in three brief bursts around 3.89, 8.29, and 8.99 s. The last recording had three passing windows clear of those bursts. `S06_sit_pul_r1` had one passing window and is the only new recording in the review-first group.

![Recording quality across participants, postures, placements, and repeats](results/key-figures/01-recording-quality.png)

[Before and after filtering](results/key-figures/02-before-and-after.png) · [Waveforms across all four conditions](results/key-figures/03-four-conditions.png) · [Condition spectra](results/condition-spectra.png)

## Study hypotheses

| Hypothesis from the study design | Six-subject pilot result |
| --- | --- |
| **H1.** The S1/S2 amplitude ratio is higher at the apex than at the pulmonic site. | Requires verified S1 and S2 labels in both locations. The quality screen detects recurring activity and does not assign individual sounds. |
| **H2.** Amplitude and higher-frequency content increase when sitting. | Averaged across sites within each participant, filtered RMS rose in **5 of 6** participants, with a median change of **+1.49 dB**. The 100–200 Hz share rose in **3 of 6**, with a median change of **−0.10 percentage points**. |
| **H3.** The posture effect differs by sensor placement. | Median sitting-minus-supine RMS change was **+2.35 dB** at the pulmonic site and **−0.04 dB** at the apex. The interaction had **3 positive and 3 negative** values for both RMS and spectral share. |

![Participant-level sitting-minus-supine contrasts and posture-by-placement interaction](results/key-figures/04-posture-contrasts.png)

## Dataset

The pilot contains **72 WAVs** from **six participants**, with three repeats in each of the four conditions. The S05 and S06 folders add 12 recordings each. The files are **30.42–33.11 s** long. The study guide planned 10 participants and 60 s per repeat.

The original WAVs are 48 kHz, 16-bit PCM with two sample-identical channels. The filtered WAVs are full-length mono files at 4 kHz and preserve the original digital amplitude scale. The filenames use the pattern `S##_POSTURE_SITE_r#.wav`. `sup` and `sit` identify posture, `pul` identifies the pulmonic site, and `apx` or `apex` identifies the apex.

## Repository layout

| Path | Contents |
| --- | --- |
| [`data/raw/`](data/raw/) | 72 original WAVs, grouped under `S01/` through `S06/` |
| [`results/filtered/`](results/filtered/) | 72 filtered WAVs, named to match the originals |
| [`results/figures/`](results/figures/) | One chart per recording with waveform detail, a power spectrum, and a spectrogram |
| [`results/key-figures/`](results/key-figures/) | Recording quality, the original filtering and condition examples, and the updated posture contrasts |
| [`results/recordings.csv`](results/recordings.csv) | File details, artifact counts, screening results, and exploratory spectral measurements |
| [`results/windows.csv`](results/windows.csv) | Timing, periodicity, and screening decisions for 360 overlapping windows |
| [`results/participant_conditions.csv`](results/participant_conditions.csv) | Eligible-repeat counts and median features for each participant and condition |
| [`results/participant_contrasts.csv`](results/participant_contrasts.csv) | Paired posture and interaction contrasts for each complete participant |
| [`results/contrast_summary.csv`](results/contrast_summary.csv) | Median, observed range, and sign counts for each contrast |
| [`results/index.html`](results/index.html) | Offline viewer with recording selection, waveforms, and audio playback. Open the local file after cloning. |
| [`src/`](src/) | Processing, figure and comparison scripts, plus the HTML viewer template |

## Processing and quality screening

1. Keep one channel from each sample-identical stereo pair and resample to 4 kHz with polyphase anti-aliasing. Apply a zero-phase Butterworth filter with nominal cutoffs of 25 and 400 Hz.
2. Screen 8-second windows at 5-second intervals, starting at 1 s. Compute the autocorrelation of a 40 ms RMS envelope to find repeating activity at lags between 0.40 and 1.40 s.
3. Keep windows with normalized autocorrelation of at least 0.35 and a candidate rate in the largest cluster within ±12% of one of the eligible rates. Exclude windows with samples at or above ±32,760 within a 150 ms margin, or an envelope peak exceeding five times the recording’s 95th-percentile envelope.
4. For each recording, select the passing window with the highest autocorrelation. Measure 25–400 Hz filtered RMS as a fraction of digital full scale (`selected_filtered_rms_fs`). Estimate power on the same interval from the raw signal using 1-second Welch segments. Compute the 25–400 Hz centroid and the percentage of that power in the 100–200 Hz band. The CSV leaves these features blank when a recording has no passing window.

## Within-participant comparisons

[`compare_conditions.py`](src/compare_conditions.py) uses recordings with at least two passing windows and both features available. It converts the selected window’s filtered RMS to dBFS using `20 × log10(RMS)`. Within each participant and condition, it takes the median across eligible repeats separately for RMS and the spectral share. All six participants had at least one eligible repeat in all four conditions. The S04 supine-pulmonic summary uses one eligible repeat.

- **Posture at each site** is sitting minus supine. For the overall posture contrast, average those two changes within each participant.
- **Posture by placement** is the apex posture change minus the pulmonic posture change.
- **Across participants**, report the median, observed minimum and maximum, and positive, negative, and zero counts. Each participant contributes one contrast per metric and comparison. Overlapping windows and repeated recordings remain within a participant.

Using one or three passing windows per recording as an eligibility check retained all six participants. The median overall RMS change was +1.47 dB with one pass required and +1.45 dB with three required. The RMS interaction still varied in sign at both thresholds.

These are descriptive pilot comparisons. Filtered RMS includes the entire selected window and depends on recording gain and sensor contact. The 100–200 Hz share is one measure of spectral content. A passing window may contain a recurring single sound or artifact. The dataset lacks synchronized ECG, a separate silence recording, and verified S1/S2 labels. Those gaps limit conclusions about sound-specific amplitudes, segmentation accuracy, and true signal-to-noise ratio.

## Reproduce the results

The pipeline was verified with Python 3.12 and the versions in [`requirements.txt`](requirements.txt). From a local clone, run:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/analyze_pcg.py data/raw results
python src/make_key_figures.py data/raw results
python src/compare_conditions.py results
```

Open `results/index.html` in a browser to select a recording and inspect its waveform and window scores. The processing script accepts source names matching the convention above. Use `--min-passing-windows` on the comparison script to check another eligibility threshold. The comparison script replaces its output files in the analysis folder, so copy `recordings.csv` to a separate analysis folder to preserve the primary results when comparing thresholds.

## How the literature informs the analysis

- Jaros et al. provide a multi-site acquisition and heartbeat detection reference. Giordano et al. provide evidence that recording location affects waveform quality and morphology. King et al.’s S1/S2 comparison used the pulmonic and tricuspid sites, so the apex comparison remains a hypothesis for this dataset. [Jaros et al. (2023)](https://doi.org/10.1038/s41598-023-41102-8) · [Giordano et al. (2023)](https://doi.org/10.22489/CinC.2023.126) · [Giordano et al. (EMBC 2025)](https://doi.org/10.1109/EMBC58623.2025.11254057) · [King et al. (2022)](https://isip.piconepress.com/conferences/ieee_spmb/2022/papers/p01_11.pdf)
- The posture literature motivates the within-participant comparisons. The patents concern posture-sensitive cardiac vibrations, the seismocardiography paper measures chest acceleration, and the S2 splitting study measures component timing. The pilot measures band-limited acoustic amplitude and spectral share. [US 8012098](https://patents.google.com/patent/US8012098B2/en) · [US 7951087](https://patents.google.com/patent/US7951087B2/en) · [Postural and longitudinal variability in seismocardiographic signals](https://doi.org/10.1088/1361-6579/acb30e) · [Variables affecting splitting of the second heart sound](https://publications.aap.org/pediatrics/article-pdf/937443/183.pdf) · [Stanford Medicine 25](https://stanfordmedicine25.stanford.edu/the25/cardiac.html)
- The tissue and BMI studies motivate care with amplitude comparisons. The pilot uses within-participant contrasts and has no tissue-thickness or BMI adjustment. [CinC breast-tissue study (2024)](https://doi.org/10.22489/CinC.2024.184) · [Fujiyoshi et al. (2024)](https://doi.org/10.3389/fcvm.2024.1372543)
- Tang et al. motivate using periodicity as a quality feature. The HSMM papers describe candidate approaches for a future S1/S2 segmentation step, with labels to be checked against a reference. [Tang et al. (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7929673/) · [Springer et al. (2016)](https://pubmed.ncbi.nlm.nih.gov/26340769/) · [Liu, Springer and Clifford (2017)](https://doi.org/10.1088/1361-6579/aa6e9f)

Study documents are the *BSP Projects 2026* course brief for Project 4 and the *PCG Posture Study Recording Sequences and Sensor Placement Guide*.
