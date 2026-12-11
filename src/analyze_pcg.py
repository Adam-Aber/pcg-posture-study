#!/usr/bin/env python3
"""Screen Project 4 PCM WAV recordings and create an offline review.

Method, data, and software citations: docs/methods-and-citations.md.
See the report for the screening rules. No validated heart-sound segmenter
is used.
"""

import argparse
import csv
import json
import re
from collections import Counter
from math import gcd
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from scipy import ndimage, signal
from scipy.io import wavfile
from heart_sounds import MEASURES, measure_cycles

FS = 4000
ENV_FS = 200
WINDOW_SECONDS = 8
HOP_SECONDS = 5
AC_THRESHOLD = 0.35
RATE_TOLERANCE = 0.12
RAIL = 32760
# Band limits follow Springer's PhysioNet preprocessing example:
# https://github.com/davidspringer/Springer-Segmentation-Code/blob/853cb535247dbea013798683ac343d9526aed973/getSpringerPCGFeatures.m#L55-L57
BASELINE = 25
CUTOFFS = (15, BASELINE, 35)
UPPER = 400
POWER_BANDS = ((BASELINE, 50), (50, 100), (100, 200), (200, UPPER))
BAND_FIELDS = tuple(f"{low}_to_{high}_hz_pct" for low, high in POWER_BANDS)
WINDOW_FEATURES = ("filtered_rms_fs", "spectral_centroid_hz", *BAND_FIELDS, "25_to_100_hz_pct")
CONDITIONS = (
    ("Supine", "Pulmonic"), ("Supine", "Apex"),
    ("Sitting", "Pulmonic"), ("Sitting", "Apex"),
)
FILENAME = re.compile(r"(S\d+)_(sup|sit)_(pul|apx|apex)_r(\d+)", re.I)
STRONG = "Strong candidate"
SELECT = "Select windows"
REVIEW = "Review first"
COLORS = {STRONG: "#1d6e65", SELECT: "#a16016", REVIEW: "#a43d51"}
PALE = {STRONG: "#d8efe8", SELECT: "#faeace", REVIEW: "#f6dce3"}
INK, RAW, FILTERED = "#1c2f40", "#6a7986", "#15796e"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
    "axes.labelcolor": INK, "axes.titlecolor": INK, "axes.edgecolor": "#c7d1d8",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "axes.axisbelow": True, "grid.color": "#e9edf0", "grid.linewidth": 0.7,
    "xtick.color": INK, "ytick.color": INK, "savefig.facecolor": "white",
})


def bandpass(samples, cutoff):
    """Apply a zero-phase Butterworth filter to a 4 kHz PCG trace."""
    # SciPy's band-pass design and forward–backward SOS filtering:
    # https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.butter.html
    # https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfiltfilt.html
    sos = signal.butter(4, (cutoff, UPPER), "bandpass", fs=FS, output="sos")
    return signal.sosfiltfilt(sos, samples)


def rms_envelope(samples):
    """Estimate local amplitude using a centered 40 ms RMS window."""
    squares = ndimage.uniform_filter1d(samples ** 2, size=int(0.040 * FS))
    return np.sqrt(np.maximum(squares, 0))


def periodicity(envelope):
    """Return normalized autocorrelation and candidate bpm for a cardiac-scale lag."""
    # Tang et al. (2021), https://doi.org/10.1155/2021/7565398, motivates
    # normalized envelope autocorrelation. The lag limits are project settings.
    centered = envelope - np.mean(envelope)
    ac = signal.correlate(centered, centered, method="fft")[len(centered) - 1:]
    if ac[0] <= 0:
        return 0.0, None
    peaks = signal.find_peaks(ac)[0]
    peaks = peaks[(peaks >= int(0.40 * ENV_FS)) & (peaks <= int(1.40 * ENV_FS))]
    if not len(peaks):
        return 0.0, None
    lag = peaks[np.argmax(ac[peaks])]
    return float(ac[lag] / ac[0]), float(60 * ENV_FS / lag)


def score_windows(filtered, starts, rail_times):
    """Screen the supplied 8 s windows and retain a consistent rate cluster.

    The windows overlap. A passing window establishes periodicity and avoids
    the screened artifacts, but it does not identify individual heart sounds.
    """
    envelope = rms_envelope(filtered)
    transient_limit = 5 * np.quantile(envelope, 0.95)
    windows = []
    for start in starts:
        stop = start + WINDOW_SECONDS
        block = envelope[start * FS:stop * FS]
        ac, rate = periodicity(block[::FS // ENV_FS])
        rail_hits = int(np.count_nonzero((rail_times >= start - 0.15) &
                                         (rail_times < stop + 0.15)))
        transient = bool(transient_limit > 0 and np.max(block) > transient_limit)
        windows.append({
            "start_s": start, "stop_s": stop, "acf": ac,
            "candidate_bpm": rate, "near_rail_samples": rail_hits,
            "large_transient": transient, "screen_pass": False,
        })

    eligible = [w for w in windows if w["acf"] >= AC_THRESHOLD and
                w["candidate_bpm"] is not None and
                not (w["near_rail_samples"] or w["large_transient"])]
    # Select the largest cluster within ±12% of one of the eligible rates.
    # Resolve ties using the summed autocorrelation of the cluster.
    best_cluster = []
    for anchor in eligible:
        bpm = anchor["candidate_bpm"]
        cluster = [w for w in eligible if abs(w["candidate_bpm"] - bpm) <= RATE_TOLERANCE * bpm]
        if (len(cluster), sum(w["acf"] for w in cluster)) > (
            len(best_cluster), sum(w["acf"] for w in best_cluster)
        ):
            best_cluster = cluster
    for w in best_cluster:
        w["screen_pass"] = True
    for w in windows:
        if w["near_rail_samples"]:
            w["screen_reason"] = "Near full scale"
        elif w["large_transient"]:
            w["screen_reason"] = "Large transient"
        elif w["acf"] < AC_THRESHOLD:
            w["screen_reason"] = "Weak periodicity"
        elif not w["screen_pass"]:
            w["screen_reason"] = "Rate differs from selected cluster"
        else:
            w["screen_reason"] = "Pass"
    return windows, envelope


def quality_label(passed, tested):
    if tested and passed >= 4 and passed / tested >= 0.75:
        return STRONG
    if passed >= 2:
        return SELECT
    return REVIEW


def decibels(power):
    return 10 * np.log10(np.maximum(power, 1e-16))


def draw_trace(ax, y, fs, color, start=0, stop=None):
    """Show min/max sample ranges per display bin on full-file plots."""
    stop = len(y) if stop is None else min(len(y), round(stop * fs))
    index = round(start * fs)
    y = y[index:stop]
    bin_size = max(1, len(y) // 1800)
    if bin_size == 1:
        ax.plot((index + np.arange(len(y))) / fs, y, color=color, lw=0.7)
        return
    blocks = y[:len(y) // bin_size * bin_size].reshape(-1, bin_size)
    t = (index + (np.arange(len(blocks)) + 0.5) * bin_size) / fs
    ax.vlines(t, blocks.min(axis=1), blocks.max(axis=1), color=color, lw=0.55)
    remainder = len(y) % bin_size
    if remainder:
        ax.plot((stop - remainder + np.arange(remainder)) / fs, y[-remainder:],
                color=color, lw=0.55)


def recording_figure(row, raw, filtered, env, windows, rail_times, spec, path):
    f_raw, p_raw, f_filtered, p_filtered = spec
    best = max(windows, key=lambda w: (w["screen_pass"], not (
        w["near_rail_samples"] or w["large_transient"]), w["acf"]), default=None)
    zoom_start = (best["start_s"] + 1.5) if best else 0
    zoom_stop = min(zoom_start + 5, row["duration_s"])
    fig, grid = plt.subplots(3, 2, figsize=(12, 8.6), layout="constrained")
    fig.suptitle(f'{row["recording"]}   |   {row["posture"]} · {row["placement"]}   |   '
                 f'{row["quality"]} ({row["windows_pass"]}/{row["windows_tested"]} windows)',
                 x=0.07, ha="left", fontsize=15, fontweight="bold")
    for ax, samples, fs, color, title in (
        (grid[0, 0], raw, row["input_hz"], RAW, "Raw waveform"),
        (grid[1, 0], filtered, FS, FILTERED, "Filtered waveform"),
    ):
        for sec in np.unique(np.floor(rail_times * 100) / 100):
            ax.axvspan(sec, sec + 0.01, color="#b73755", alpha=0.8, lw=0, zorder=5)
        ax.axvspan(zoom_start, zoom_stop, color="#dcebe8", lw=0)
        draw_trace(ax, samples, fs, color)
        ax.set(xlim=(0, row["duration_s"]), ylabel="Fraction of full scale")
        ax.set_title(title, loc="left", fontweight="bold")
    grid[1, 0].set_xlabel("Time (s)")

    # Show the same five seconds with exact samples and independent y axes.
    for ax, samples, fs, color, title in (
        (grid[0, 1], raw, row["input_hz"], RAW, "Raw detail"),
        (grid[1, 1], filtered, FS, FILTERED, "Filtered detail and 40 ms RMS envelope"),
    ):
        first, last = round(zoom_start * fs), round(zoom_stop * fs)
        ax.plot(np.arange(first, min(last, len(samples))) / fs, samples[first:last],
                color=color, lw=0.55)
        ax.set(xlim=(zoom_start, zoom_stop), ylabel="Fraction of full scale")
        ax.set_title(title, loc="left", fontweight="bold")
    first, last = round(zoom_start * FS), min(round(zoom_stop * FS), len(env))
    grid[1, 1].plot(np.arange(first, last) / FS, env[first:last], color="#ac681f", lw=1.1)
    grid[1, 1].set_xlabel("Time (s)")

    ax = grid[2, 0]
    ax.axvspan(BASELINE, UPPER, color="#dcebe8", lw=0)
    ax.plot(f_raw[f_raw <= 650], decibels(p_raw[f_raw <= 650]), color=RAW, label="Raw", lw=1)
    ax.plot(f_filtered[f_filtered <= 650], decibels(p_filtered[f_filtered <= 650]),
            color=FILTERED, label="Filtered", lw=1)
    ax.set(xlim=(0, 650), xlabel="Frequency (Hz)", ylabel="PSD (dBFS/Hz)")
    ax.set_title("Power spectrum", loc="left", fontweight="bold")
    ax.legend(loc="upper right", frameon=False, ncol=2)

    ax = grid[2, 1]
    f, t, p = signal.spectrogram(filtered, FS, window="hann", nperseg=512, noverlap=448,
                                 scaling="density")
    values = decibels(p[f <= 420])
    top = float(np.quantile(values, 0.97))
    col = ax.pcolormesh(t, f[f <= 420], values, shading="auto", cmap="viridis",
                        vmin=top - 55, vmax=top, rasterized=True)
    ax.grid(False)
    ax.set(xlim=(0, row["duration_s"]), ylim=(0, 420), xlabel="Time (s)", ylabel="Frequency (Hz)")
    ax.set_title("Filtered spectrogram", loc="left", fontweight="bold")
    fig.colorbar(col, ax=ax, label="dBFS/Hz", pad=0.015)
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return zoom_start, zoom_stop


def window_features(raw, input_rate, filtered):
    """Measure RMS and raw Welch spectral features on the same interval."""
    features = dict.fromkeys(WINDOW_FEATURES)
    features["filtered_rms_fs"] = float(np.sqrt(np.mean(filtered ** 2)))
    # Welch (1967): https://doi.org/10.1109/TAU.1967.1161901
    frequencies, power = signal.welch(raw, input_rate, nperseg=input_rate)
    in_band = (frequencies >= BASELINE) & (frequencies <= UPPER)
    total = np.sum(power[in_band])
    if total:
        features["spectral_centroid_hz"] = float(np.sum(frequencies[in_band] * power[in_band]) / total)
        for field, (low, high) in zip(BAND_FIELDS, POWER_BANDS):
            upper = frequencies <= high if high == UPPER else frequencies < high
            features[field] = float(100 * np.sum(power[(frequencies >= low) & upper]) / total)
        features["25_to_100_hz_pct"] = features[BAND_FIELDS[0]] + features[BAND_FIELDS[1]]
    return features


def median_or_none(rows, field):
    """Summarize available data and leave a blank when no estimate exists."""
    values = [row[field] for row in rows if row[field] is not None]
    return float(np.median(values)) if values else None


def analyze(path, out):
    """Filter one source WAV, score its windows and write its audio and plot."""
    match = FILENAME.fullmatch(path.stem)
    sid, posture_code, site_code, repetition = match.groups()
    input_hz, pcm = wavfile.read(path, mmap=True)
    if pcm.dtype != np.int16 or input_hz <= 2 * UPPER:
        raise ValueError(f"{path.name}: expected 16-bit PCM sampled above {2 * UPPER} Hz.")
    channels = 1 if pcm.ndim == 1 else pcm.shape[1]
    if channels > 1 and not np.all(pcm == pcm[:, :1]):
        raise ValueError(f"{path.name}: channels differ. Choose the PCG channel explicitly.")
    mono = pcm if pcm.ndim == 1 else pcm[:, 0]
    raw = mono.astype(np.float64) / 32768
    duration = len(raw) / input_hz
    if duration < 3:
        raise ValueError(f"{path.name}: at least 3 s is needed for plotting.")
    rail_times = np.flatnonzero((mono >= RAIL) | (mono <= -RAIL)) / input_hz
    divisor = gcd(FS, input_hz)
    # Polyphase antialias filtering: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.resample_poly.html
    resampled = signal.resample_poly(raw, FS // divisor, input_hz // divisor)
    starts = list(range(1, int(duration - 1 - WINDOW_SECONDS) + 1, HOP_SECONDS))
    filtered = bandpass(resampled, BASELINE)
    windows, envelope = score_windows(filtered, starts, rail_times)
    sensitivity = {}
    for cutoff in CUTOFFS:
        trial = windows if cutoff == BASELINE else score_windows(
            bandpass(resampled, cutoff), starts, rail_times
        )[0]
        sensitivity[cutoff] = sum(w["screen_pass"] for w in trial)
    inner = slice(input_hz, -input_hz)
    inner_resampled = slice(FS, -FS)
    f_raw, p_raw = signal.welch(raw[inner], input_hz, nperseg=2 * input_hz)
    f_filtered, p_filtered = signal.welch(filtered[inner_resampled], FS, nperseg=2 * FS)
    power = np.sum(p_raw)
    low_pct = 100 * np.sum(p_raw[f_raw < BASELINE]) / power if power else None
    good = [w for w in windows if w["screen_pass"]]
    rates = [w["candidate_bpm"] for w in good]

    # Retain this interval for the example figure. Recording features below
    # use all passing windows, reduced to one median per recording.
    best = max(good, key=lambda w: w["acf"], default=None)
    beats = []
    for window in windows:
        window.update(dict.fromkeys((*WINDOW_FEATURES, *MEASURES)))
        window["sound_pairs"] = 0
        if not window["screen_pass"]:
            continue
        start, stop = window["start_s"], window["stop_s"]
        filtered_slice = slice(start * FS, stop * FS)
        samples = filtered[filtered_slice]
        window.update(window_features(raw[start * input_hz:stop * input_hz], input_hz, samples))
        pairs = measure_cycles(samples, envelope[filtered_slice], FS, ENV_FS, window["candidate_bpm"])
        window["sound_pairs"] = len(pairs)
        for field in MEASURES:
            window[field] = median_or_none(pairs, field)
        for pair in pairs:
            beats.append({
                "recording": path.stem, "window_start_s": start,
                **{field: start + pair[field] for field in ("s1_s", "s2_s", "next_s1_s")},
                **{field: pair[field] for field in MEASURES},
            })

    row = {
        "recording": path.stem, "participant": sid.upper(),
        "posture": "Supine" if posture_code.lower() == "sup" else "Sitting",
        "placement": "Pulmonic" if site_code.lower() == "pul" else "Apex",
        "repeat": int(repetition), "duration_s": duration, "input_hz": input_hz,
        "input_channels": channels, "channels_identical": channels > 1, "output_hz": FS,
        "raw_dc_fs": float(np.mean(raw)), "raw_peak_fs": float(np.max(np.abs(raw))),
        "raw_rms_ac_fs": float(np.std(raw)), "filtered_rms_fs": float(np.std(filtered)),
        "raw_ac_power_below_25_hz_pct": None if low_pct is None else float(low_pct),
        "near_rail_samples": len(rail_times),
        "first_near_rail_s": float(rail_times[0]) if len(rail_times) else None,
        "last_near_rail_s": float(rail_times[-1]) if len(rail_times) else None,
        "windows_pass": len(good), "windows_tested": len(windows),
        "quality": quality_label(len(good), len(windows)),
        "windows_pass_15_hz": sensitivity[15], "windows_pass_35_hz": sensitivity[35],
        "median_window_acf": float(np.median([w["acf"] for w in windows])) if windows else None,
        "candidate_bpm": float(np.median(rates)) if len(rates) >= 2 else None,
        "selected_start_s": best["start_s"] if best else None,
        "selected_stop_s": best["stop_s"] if best else None,
        "waveform": f"figures/{path.stem}.png", "filtered_wav": f"filtered/{path.stem}.wav",
        "segmented_windows": sum(w["sound_pairs"] > 0 for w in good),
        **{f"median_{field}": median_or_none(good, field) for field in (*WINDOW_FEATURES, *MEASURES)},
    }
    # Preserve the input's amplitude scale, without per-file gain changes.
    output_pcm = np.rint(filtered * 32768)
    row["output_rail_samples"] = int(np.count_nonzero((output_pcm < -32768) | (output_pcm > 32767)))
    wavfile.write(out / row["filtered_wav"], FS, np.clip(output_pcm, -32768, 32767).astype(np.int16))
    spec = f_raw, p_raw, f_filtered, p_filtered
    row["detail_start_s"], row["detail_stop_s"] = recording_figure(
        row, raw, filtered, envelope, windows, rail_times, spec, out / row["waveform"]
    )
    zoom = slice(round(row["detail_start_s"] * FS), round(row["detail_stop_s"] * FS))
    return row, windows, beats, (filtered[zoom], f_raw[f_raw <= 650], p_raw[f_raw <= 650])


def figure_quality(rows, output):
    participants = sorted({row["participant"] for row in rows})
    repeat_count = max(row["repeat"] for row in rows)
    slots = {condition: index for index, condition in enumerate(CONDITIONS)}
    matrix = np.zeros((len(participants), 4 * repeat_count))
    badges = {}
    for row in rows:
        i = participants.index(row["participant"])
        j = slots[row["posture"], row["placement"]] * repeat_count + row["repeat"] - 1
        matrix[i, j] = {REVIEW: 1, SELECT: 2, STRONG: 3}[row["quality"]]
        badges[i, j] = f'{row["windows_pass"]}/{row["windows_tested"]}'
        if row["near_rail_samples"]:
            badges[i, j] += "*"
    fig, ax = plt.subplots(figsize=(11.6, 2.5 + 0.51 * len(participants)))
    fig.subplots_adjust(left=0.09, right=0.98, top=0.70, bottom=0.23)
    fig.text(0.09, 0.92, "Which recordings have a repeatable heartbeat pattern?",
             fontsize=16, fontweight="bold")
    fig.text(0.09, 0.83, "Each cell shows how many screening windows passed in one recording.",
             fontsize=10)
    ax.imshow(matrix, cmap=ListedColormap(["#edf0f2", PALE[REVIEW], PALE[SELECT], PALE[STRONG]]),
              vmin=0, vmax=3, aspect="auto")
    ax.grid(False)
    for (i, j), badge in badges.items():
        ax.text(j, i, badge, ha="center", va="center", fontweight="bold", fontsize=10)
    ax.set_xticks(np.arange(4 * repeat_count), [f"r{i + 1}" for i in range(repeat_count)] * 4)
    ax.set_yticks(np.arange(len(participants)), participants)
    ax.tick_params(length=0)
    for i, cond in enumerate(CONDITIONS):
        ax.text(i * repeat_count + (repeat_count - 1) / 2, 1.045, " · ".join(cond),
                transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=10, fontweight="bold")
        if i:
            ax.axvline(i * repeat_count - 0.5, color="white", lw=2)
    for i in range(1, len(participants)):
        ax.axhline(i - 0.5, color="white", lw=1)
    for x, label in ((0.09, STRONG), (0.25, SELECT), (0.39, REVIEW)):
        fig.text(x, 0.075, label, fontsize=9, color=COLORS[label], fontweight="bold")
    fig.text(0.52, 0.075, "* Some samples reached the digital limit", fontsize=9)
    fig.savefig(output, dpi=155)
    plt.close(fig)


def figure_conditions(rows, details, out):
    by_condition = [[(i, r) for i, r in enumerate(rows) if
                     (r["posture"], r["placement"]) == cond] for cond in CONDITIONS]
    # Prefer one participant for all four examples whenever possible.
    participants = sorted({row["participant"] for row in rows})
    best_subject = max(participants, key=lambda sid: sum(
        max((r["windows_pass"] for _, r in group if r["participant"] == sid), default=0)
        for group in by_condition
    ))
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 6), layout="constrained")
    fig.suptitle(f"Filtered heart sounds across the four conditions · {best_subject}",
                 x=0.06, ha="left", fontsize=16, fontweight="bold")
    for ax, items, condition in zip(axes.flat, by_condition, CONDITIONS):
        matches = [(i, r) for i, r in items if r["participant"] == best_subject]
        if not matches:
            ax.set_visible(False)
            continue
        i, row = max(matches, key=lambda pair: (
            pair[1]["windows_pass"], pair[1]["median_window_acf"] or 0
        ))
        y = details[i][0]
        ax.plot(np.arange(len(y)) / FS + row["detail_start_s"], y, color=FILTERED, lw=0.65)
        ax.set(xlabel="Time in original recording (s)", ylabel="Fraction of full scale")
        ax.set_title(f'{" · ".join(condition)}  |  r{row["repeat"]}', loc="left", fontweight="bold")
    fig.savefig(out / "condition-waveforms.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11.5, 4.5), layout="constrained")
    ax.axvspan(BASELINE, UPPER, color="#e2efeb", lw=0)
    for group, condition, color in zip(by_condition, CONDITIONS,
                                       ("#226a68", "#8554a2", "#ac681f", "#3868ae")):
        if not group:
            continue
        x = details[group[0][0]][1]
        shapes = []
        for i, _ in group:
            f, p = details[i][1:]
            p = np.interp(x, f, p)
            power = np.sum(p[(x >= BASELINE) & (x <= UPPER)]) * (x[1] - x[0])
            if power:
                shapes.append(p / power)
        if shapes:
            ax.plot(x, decibels(np.median(shapes, axis=0)), color=color,
                    label=" · ".join(condition), lw=1.5)
    ax.set(xlim=(0, 600), xlabel="Frequency (Hz)", ylabel="Relative PSD (dB/Hz)")
    ax.set_title("Raw spectra by posture and placement", loc="left",
                 fontsize=16, fontweight="bold")
    ax.legend(loc="upper right", frameon=False)
    fig.savefig(out / "condition-spectra.png", dpi=150)
    plt.close(fig)


def write_csv(path, rows, columns=None):
    """Write numeric results without exporting Python's spelling for missing values."""
    if not rows and columns is None:
        return
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=columns if columns is not None else rows[0].keys())
        writer.writeheader()
        for row in rows:
            writer.writerow({key: format(val, ".8g") if isinstance(val, float) else val
                             for key, val in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Folder containing the original WAVs")
    parser.add_argument("output", type=Path, help="Folder for the plots, data and offline viewer")
    args = parser.parse_args()
    source, out = args.input.resolve(), args.output.resolve()
    if out.is_relative_to(source):
        parser.error("Choose an output folder outside the source recordings folder.")
    paths = sorted(p for p in source.rglob("*")
                   if p.is_file() and p.suffix.lower() == ".wav" and FILENAME.fullmatch(p.stem))
    if not paths:
        parser.error("No WAVs matching S##_sup/sit_pul/apx/apex_r#.wav were found.")
    names = [path.stem.lower().replace("_apex_", "_apx_") for path in paths]
    if len(set(names)) != len(names):
        parser.error("Duplicate participant, posture, placement and repetition identifiers.")
    for folder in ("figures", "filtered"):
        (out / folder).mkdir(parents=True, exist_ok=True)
    rows, windows_by_name, beats, details = [], {}, [], []
    for path in paths:
        row, windows, recording_beats, detail = analyze(path, out)
        print(f'{row["recording"]}: {row["quality"]} ({row["windows_pass"]}/{row["windows_tested"]})',
              flush=True)
        rows.append(row)
        windows_by_name[path.stem] = windows
        beats.extend(recording_beats)
        details.append(detail)
    figure_quality(rows, out / "quality-overview.png")
    figure_conditions(rows, details, out)
    write_csv(out / "recordings.csv", rows)
    write_csv(out / "windows.csv", [
        {"recording": name, **window}
        for name, windows in windows_by_name.items() for window in windows
    ])
    write_csv(out / "sound_pairs.csv", beats, (
        "recording", "window_start_s", "s1_s", "s2_s", "next_s1_s", *MEASURES,
    ))
    template_path = Path(__file__).resolve().with_name("review_template.html")
    template = template_path.read_text(encoding="utf-8")
    payload = json.dumps({"recordings": rows, "windows": windows_by_name}, allow_nan=False)
    (out / "index.html").write_text(template.replace("__RECORDING_DATA__", payload),
                                    encoding="utf-8")
    print(Counter(r["quality"] for r in rows))


if __name__ == "__main__":
    main()
