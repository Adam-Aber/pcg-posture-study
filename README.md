# PCG posture and sensor placement

BSP Project 4 explores phonocardiography (PCG), the recording of heart sounds. Six participants were recorded **supine and sitting** at the **pulmonic site and apex**. This repository contains the original WAVs, filtered signals, quality checks, and descriptive measurements of frequency content and repeat-to-repeat variation.

## Which condition gave the clearest recordings?

**Sitting at the apex gave the most consistently usable recordings in this pilot.** It had the highest fraction of passing windows, **72 of 90 (80.0%)**, and all **18 recordings** had at least two passes. **Supine at the apex had the weakest periodicity**, with **56 of 90 windows passing (62.2%)** and **34 windows failing the periodicity threshold**, compared with 14 at the sitting apex.

![Window quality, eligible recordings, and strong recordings in all four conditions](results/key-figures/09-quality-by-condition.png)

The apex led at the sitting posture, and the pulmonic site led at the supine posture. Supine at the pulmonic site had the most strong recordings (**13 of 18**, compared with 12 at the sitting apex). Sitting at the pulmonic site had the highest median filtered RMS across participants. The window counts include overlapping intervals. At a 35 Hz lower cutoff, sitting at the apex and supine at the pulmonic site tied for the most passing windows. These rankings describe signal usability under this screen for the six participants and this recording setup. [Condition quality and cutoff counts](results/condition_quality.csv) · [Paired amplitude comparisons](results/key-figures/04-posture-contrasts.png)

## Annotated signal and filter choice

![Filtered PCG waveform with tentative S1 and S2 peaks, RMS envelope, and cycle interval](results/key-figures/07-annotated-pcg.png)

The markers show two recurring sound pairs in a real recording. Short and long gaps support tentative S1/S2 labels. The analysis used envelope periodicity to score windows and had no synchronized ECG for verifying these labels. [Springer et al. (2016)](https://doi.org/10.1109/TBME.2015.2475278)

![Raw and filtered spectra on the same recorded interval with the 25 and 400 Hz cutoffs marked](results/key-figures/08-filter-band.png)

The **25–400 Hz** range follows a published preprocessing example from Springer's PhysioNet code. The darker shading marks 25–100 Hz, which held most of the measured within-band power. The 15, 25 and 35 Hz lower cutoffs yielded 256, 254 and 233 passing windows, respectively, with the upper cutoff held at 400 Hz. [Springer's filter source](https://github.com/davidspringer/Springer-Segmentation-Code/blob/853cb535247dbea013798683ac343d9526aed973/getSpringerPCGFeatures.m#L55-L57) · [Report methods and citations](docs/methods-and-citations.md)

## What the pilot shows

- **254 of 360 windows** passed screening. **38 recordings** had four or five passing windows, **27** had two or three, and **7** had zero or one. Weak periodicity accounted for 98 of the 106 rejected windows.
- The **25–400 Hz band-pass** makes recurring heart sounds easier to distinguish in many recordings. A median of 83% of the raw AC power fell below 25 Hz. That band can contain both motion artifact and cardiac content.
- **Clipping** occurred in `S04_sit_pul_r1` between 1.03 and 2.43 s, `S04_sit_pul_r2` around 13.48 s, and `S06_sit_apx_r1` in three brief bursts around 3.89, 8.29, and 8.99 s. The S06 apex recording had three passing windows clear of those bursts.

![Recording quality across participants, postures, placements, and repeats](results/key-figures/01-recording-quality.png)

[Before and after filtering](results/key-figures/02-before-and-after.png) · [Waveforms across all four conditions](results/key-figures/03-four-conditions.png) · [Condition spectra](results/condition-spectra.png)

## Frequency and repeatability

- **Power was concentrated at the low end of the analyzed band.** Across 65 recordings with at least two passing windows, a median **99.1%** of raw 25–400 Hz power was between **25 and 100 Hz**. The middle half of recordings fell between **98.3% and 99.5%**. The measured distribution reflects the sensor, contact, and any remaining motion as well as cardiac sound.
- **A recurring cycle could be estimated in 65 recordings.** The median candidate rate was **78.9 cycles per minute**, with a range of **54.4–99.2**. These estimates come from recurrence of the audio envelope and have no synchronized ECG reference.
- **18 participant–condition sets** had all three repeats pass the recording-level eligibility rule. The median largest-minus-smallest difference within those sets was **4.46 bpm** for candidate cycle rate, **1.32 dB** for filtered RMS, and **2.39 Hz** for spectral centroid. Some sets varied by up to **13.28 bpm** in estimated rate.

[Frequency content figure](results/key-figures/05-frequency-content.png) · [Repeat-to-repeat variation figure](results/key-figures/06-repeat-spread.png)

## Dataset

The pilot contains **72 WAVs** from **six participants**, with three repeats in each of the four conditions. The files are **30.42–33.11 s** long.

The original WAVs are 48 kHz, 16-bit PCM with two sample-identical channels. The filtered WAVs are full-length mono files at 4 kHz and preserve the original digital amplitude scale. The filenames use the pattern `S##_POSTURE_SITE_r#.wav`. `sup` and `sit` identify posture, `pul` identifies the pulmonic site, and `apx` or `apex` identifies the apex.

## Repository layout

| Path | Contents |
| --- | --- |
| [`data/raw/`](data/raw/) | 72 original WAVs, grouped under `S01/` through `S06/` |
| [`results/filtered/`](results/filtered/) | 72 filtered WAVs, named to match the originals |
| [`results/figures/`](results/figures/) | One chart per recording with waveform detail, a power spectrum, and a spectrogram |
| [`results/key-figures/`](results/key-figures/) | Quality, waveform examples, frequency content, repeat variation, and posture contrasts |
| [`results/recordings.csv`](results/recordings.csv) | File details, artifact counts, screening results, and exploratory spectral measurements |
| [`results/windows.csv`](results/windows.csv) | Timing, periodicity, and screening decisions for 360 overlapping windows |
| [`results/condition_quality.csv`](results/condition_quality.csv) | Window passes and recording eligibility by posture and placement, plus cutoff sensitivity |
| [`results/frequency_summary.csv`](results/frequency_summary.csv) | Distribution of 25–400 Hz power across sub-bands |
| [`results/repeatability.csv`](results/repeatability.csv) | Eligible-repeat counts, feature medians, and ranges by participant and condition |
| [`results/participant_conditions.csv`](results/participant_conditions.csv) | Eligible-repeat counts and median features for each participant and condition |
| [`results/participant_contrasts.csv`](results/participant_contrasts.csv) | Paired posture and interaction contrasts for each complete participant |
| [`results/contrast_summary.csv`](results/contrast_summary.csv) | Median, observed range, and sign counts for each contrast |
| [`results/index.html`](results/index.html) | Offline viewer with recording selection, waveforms, and audio playback. Open the local file after cloning. |
| [`src/`](src/) | Processing, figure and comparison scripts, plus the HTML viewer template |
| [`docs/methods-and-citations.md`](docs/methods-and-citations.md) | Report-ready methods, published references, and software credits |

## Processing and quality screening

1. Keep one channel from each sample-identical stereo pair and resample to 4 kHz with polyphase anti-aliasing. Apply a zero-phase Butterworth filter with nominal cutoffs of 25 and 400 Hz.
2. Screen 8-second windows at 5-second intervals, starting at 1 s. Compute the autocorrelation of a 40 ms RMS envelope to find repeating activity at lags between 0.40 and 1.40 s.
3. Keep windows with normalized autocorrelation of at least 0.35 and a candidate rate in the largest cluster within ±12% of one of the eligible rates. Exclude windows with samples at or above ±32,760 within a 150 ms margin, or an envelope peak exceeding five times the recording’s 95th-percentile envelope.
4. For each recording, select the passing window with the highest autocorrelation. Measure 25–400 Hz filtered RMS as a fraction of digital full scale (`selected_filtered_rms_fs`). Estimate power on the same interval from the raw signal using 1-second Welch segments. Compute the 25–400 Hz centroid and the shares of power in four bands spanning 25–400 Hz. The combined 25–100 Hz share sums the first two bands within each recording. The CSV leaves features blank when a recording has no passing window.

## Exploratory summaries

[`describe_recordings.py`](src/describe_recordings.py) uses one selected interval per recording with at least two passing windows. The frequency table reports the median and quartiles across eligible recordings. The cycle rate is the median candidate bpm across a recording’s passing windows. The repeat table records the median and spread for each participant and condition. Spread is the largest value minus the smallest across repeats. Cycle rate is in bpm, the power-weighted mean frequency (spectral centroid) is in Hz, and RMS is expressed in dB relative to digital full scale. The repeat figure uses sets with three eligible repeats to put spreads on the same footing.

[`compare_conditions.py`](src/compare_conditions.py) uses recordings with at least two passing windows and both features available. It converts filtered RMS to dBFS using `20 × log10(RMS)` and summarizes eligible repeats within each participant and condition before taking differences. The [posture contrasts](results/key-figures/04-posture-contrasts.png) are an additional descriptive view of the same recordings.

- **Posture at each site** is sitting minus supine. For the overall posture contrast, average those two changes within each participant.
- **Posture by placement** is the apex posture change minus the pulmonic posture change.
- **Across participants**, report the median, observed minimum and maximum, and positive, negative, and zero counts. Each participant contributes one contrast per metric and comparison. Overlapping windows and repeated recordings remain within a participant.

Filtered RMS includes the entire selected window and depends on recording gain and sensor contact. Overlapping windows and repeated recordings remain within a participant. A passing window may contain a recurring single sound or artifact. The dataset lacks synchronized ECG, a separate silence recording, and verified sound labels. Those gaps limit conclusions about individual sound amplitudes, validated heart rate, and true signal-to-noise ratio.

## Reproduce the results

The pipeline was verified with Python 3.12 and the versions in [`requirements.txt`](requirements.txt). From a local clone, run:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/analyze_pcg.py data/raw results
python src/make_key_figures.py data/raw results
python src/describe_recordings.py results
python src/compare_conditions.py results
python src/make_report_figures.py data/raw results
```

Open `results/index.html` in a browser to select a recording and inspect its waveform and window scores. The processing script accepts source names matching the convention above. Use `--min-passing-windows` on the comparison script to check another eligibility threshold. The comparison script replaces its output files in the analysis folder, so copy `recordings.csv` to a separate analysis folder to preserve the primary results when comparing thresholds.

The [methods and citations](docs/methods-and-citations.md) link each processing step to its source and identify the settings chosen for this project. The annotation, spectrum and condition-ranking graphics are widescreen PNGs for use in PowerPoint.
