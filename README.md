# PCG posture and sensor placement

BSP Project 4 investigates how body posture and chest sensor placement affect phonocardiography (PCG), the recording of heart sounds. This repository contains the original recordings, processed signals, analysis code, and signal-quality review for the four-participant pilot.

## What the pilot shows

- **23 strong candidates** had four or five passing windows. **19 recordings** had two or three passing windows, and **6 recordings** had zero or one and should be reviewed first.
- The **25–400 Hz band-pass** makes recurring heart sounds easier to distinguish in many recordings. A median of 83% of the raw AC power fell below 25 Hz. That band can contain both motion artifact and cardiac content.
- Two files show **clipping**. `S04_sit_pul_r1` clipped in brief bursts between 1.03 and 2.43 s. `S04_sit_pul_r2` clipped around 13.48 s and had zero passing windows.
- **S03** provides a strong example for each of the four conditions.

![Recording quality across participants, postures, placements, and repeats](results/key-figures/01-recording-quality.png)

[Before and after filtering](results/key-figures/02-before-and-after.png) · [Waveforms across all four conditions](results/key-figures/03-four-conditions.png) · [Condition spectra](results/condition-spectra.png)

## Dataset

The pilot contains **48 WAVs** from **4 participants**, with three repeats for every combination of **supine or sitting** and **pulmonic or apex** placement. The files are 30.64–33.11 s long. The study guide planned 10 participants and 60 s per repeat.

The original WAVs are 48 kHz, 16-bit PCM with two sample-identical channels. The filtered WAVs are full-length mono files at 4 kHz and preserve the original digital amplitude scale. The filenames use the pattern `S##_POSTURE_SITE_r#.wav`. `sup` and `sit` identify posture, `pul` identifies the pulmonic site, and `apx` or `apex` identifies the apex.

## Repository layout

| Path | Contents |
| --- | --- |
| [`data/raw/`](data/raw/) | 48 original WAVs, grouped by participant under `S01/` through `S04/` |
| [`results/filtered/`](results/filtered/) | 48 filtered WAVs, named to match the originals |
| [`results/figures/`](results/figures/) | One chart per recording with waveform detail, a power spectrum, and a spectrogram |
| [`results/key-figures/`](results/key-figures/) | Three summary figures for the quality screen, filtering, and the four conditions |
| [`results/recordings.csv`](results/recordings.csv) | File details, artifact counts, screening results, and exploratory spectral measurements |
| [`results/windows.csv`](results/windows.csv) | The timing, periodicity score, and screening result for each of 240 overlapping windows |
| [`results/index.html`](results/index.html) | Offline viewer with recording selection, waveforms, and audio playback. Open the local file after cloning. |
| [`src/`](src/) | Processing script, summary-figure script, and HTML viewer template |

## Processing and quality screening

1. Keep one channel from each sample-identical stereo pair and resample to 4 kHz with polyphase anti-aliasing. Apply a zero-phase Butterworth filter with nominal cutoffs of 25 and 400 Hz.
2. Screen 8-second windows at 5-second intervals, starting at 1 s. Compute the autocorrelation of a 40 ms RMS envelope to find repeating activity at lags between 0.40 and 1.40 s.
3. Keep windows with a normalized autocorrelation of at least 0.35 and a candidate rate within the dominant ±12% cluster. Flag windows near digital saturation or when the envelope peak exceeds five times the recording’s 95th-percentile envelope.
4. Export full-length filtered WAVs, plots, and screening metrics. The window table identifies intervals to avoid for feature extraction. It preserves the timing of clipped and noisy segments.

The screening thresholds prioritize windows for manual review. A passing window may contain a recurring single sound or artifact. The dataset has no synchronized ECG, separate silence recording, or verified S1/S2 labels, so segmentation accuracy and true signal-to-noise ratio remain unknown. Four participants provide pilot evidence, with the three repeats nested within each participant and condition.

## Reproduce the results

The pipeline was verified with Python 3.12 and the versions in [`requirements.txt`](requirements.txt). From a local clone, run:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/analyze_pcg.py data/raw results
python src/make_key_figures.py data/raw results
```

Open `results/index.html` in a browser to select a recording and inspect its waveform and window scores. Use `results/recordings.csv` for one row per recording and `results/windows.csv` for the detailed screening decisions.

## References

- BSP Projects 2026 course brief, Project 4. Study protocol from the *PCG Posture Study Recording Sequences and Sensor Placement Guide*.
- Jaros et al. (2023), [Novel phonocardiography system for heartbeat detection from various locations](https://doi.org/10.1038/s41598-023-41102-8).
- Tang et al. (2021), [Automated signal quality assessment for heart sound signal by novel features and evaluation in open public datasets](https://pmc.ncbi.nlm.nih.gov/articles/PMC7929673/).
- Springer et al. (2016), [Logistic regression-HSMM-based heart sound segmentation](https://pubmed.ncbi.nlm.nih.gov/26340769/). A reference for subsequent S1/S2 segmentation.
