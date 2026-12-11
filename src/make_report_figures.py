#!/usr/bin/env python3
"""Reproduce the annotated PCG, filter, and recording-quality figures.

Run after analyze_pcg.py: python src/make_report_figures.py data/raw results
See docs/methods-and-citations.md for the source data, methods, and software
citations. The S1/S2 markers illustrate the timing-based detector on one
excerpt. They are estimates without synchronized ECG.
"""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal
from scipy.io import wavfile

from analyze_pcg import (
    BASELINE, CONDITIONS, FILTERED, FS, INK, RAW, STRONG, UPPER,
    decibels, rms_envelope, write_csv,
)

EXAMPLE = "S02_sit_apx_r2"
SOUND_COLORS = ("#15796e", "#6e4595")


def new_figure(title, subtitle, credit):
    """Create a widescreen PNG layout shared by the README and PowerPoint."""
    fig = plt.figure(figsize=(12.8, 7.2))
    fig.text(0.075, 0.94, title, fontsize=24, weight="bold", va="top")
    fig.text(0.075, 0.865, subtitle, fontsize=12, color=RAW, va="top")
    fig.text(0.075, 0.047, credit, fontsize=10, color=RAW)
    return fig


def save(fig, path):
    fig.savefig(path, dpi=185, facecolor="white")
    plt.close(fig)


def waveform_figure(analysis, example, output):
    """Illustrate exported sound labels and the acoustic SNR measurement."""
    fs, pcm = wavfile.read(analysis / "filtered" / f"{EXAMPLE}.wav", mmap=True)
    if fs != FS or pcm.ndim != 1:
        raise ValueError(f"{EXAMPLE}: expected the exported {FS} Hz mono recording.")
    filtered = pcm.astype(float) / 32768
    envelope = rms_envelope(filtered)
    with (analysis / "sound_pairs.csv").open(newline="", encoding="utf-8") as file:
        pairs = [
            row for row in csv.DictReader(file)
            if row["recording"] == EXAMPLE and row["window_start_s"] == example["selected_start_s"]
        ][3:5]
    if len(pairs) != 2:
        raise ValueError(f"{EXAMPLE}: the annotated excerpt needs two complete cycles.")
    peaks = [float(row[field]) for row in pairs for field in ("s1_s", "s2_s")]
    start, stop = peaks[0] - 0.22, peaks[3] + 0.30
    interval = peaks[2] - peaks[0]
    fig = new_figure(
        "Two recurring heart-sound pairs in the PCG",
        "S02 sitting at the apex, repeat 2",
        "Timing context from Springer et al. (2016). S1 and S2 labels are tentative.",
    )
    ax = fig.add_axes((0.105, 0.18, 0.835, 0.54))
    lo, hi = round(start * FS), round(stop * FS)
    seconds = np.arange(lo, hi) / FS
    ax.plot(seconds, filtered[lo:hi], color=INK, lw=0.85, label="Filtered waveform")
    ax.plot(seconds, envelope[lo:hi], color="#a26417", lw=1.6, label="40 ms RMS envelope")
    for i, t in enumerate(peaks):
        color = SOUND_COLORS[i % 2]
        ax.axvspan(t - 0.04, t + 0.04, color=color, alpha=0.13, zorder=0)
        amplitude = envelope[round(t * FS)]
        ax.scatter(t, amplitude, color=color, s=22, zorder=4)
        ax.annotate(f"Candidate S{i % 2 + 1}", (t, amplitude), (t, 0.232),
                    ha="center", va="bottom", color=color, fontsize=11, weight="bold",
                    arrowprops={"arrowstyle": "-", "color": color, "lw": 0.9})
    ax.annotate("", (peaks[2], -0.172), (peaks[0], -0.172),
                arrowprops={"arrowstyle": "<->", "color": INK, "lw": 1.1})
    ax.text((peaks[0] + peaks[2]) / 2, -0.185,
            f"Cycle interval {interval:.3f} s", ha="center", va="top", fontsize=11)
    gap = peaks[2] - peaks[1]
    quiet_start, quiet_stop = peaks[1] + 0.3 * gap, peaks[1] + 0.7 * gap
    ax.axvspan(quiet_start, quiet_stop, color="#b48234", alpha=0.12, zorder=0)
    ax.text((quiet_start + quiet_stop) / 2, 0.075, "SNR background",
            ha="center", color="#7c4c0e", fontsize=10)
    ax.set(xlim=(start, stop), ylim=(-0.22, 0.27),
           xlabel="Time in original recording (s)", ylabel="Amplitude (fraction of full scale)")
    ax.set_xticks(np.arange(np.ceil(start * 5), np.floor(stop * 5) + 1) / 5)
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.04), frameon=False, ncol=2)
    save(fig, output / "07-annotated-pcg.png")


def filter_figure(raw, analysis, recording, output):
    """Show the same passing interval before and after the documented filter."""
    start, stop = int(recording["selected_start_s"]), int(recording["selected_stop_s"])
    fig = new_figure(
        "What the 25–400 Hz filter changes",
        "Raw and filtered spectra on the same 8 s interval from S02 sitting at the apex",
        "Band limits follow Springer’s PhysioNet code. Power spectra use Welch (1967).",
    )
    ax = fig.add_axes((0.105, 0.18, 0.83, 0.52))
    ax.axvspan(BASELINE, UPPER, color=FILTERED, alpha=0.08)
    ax.axvspan(BASELINE, 100, color=FILTERED, alpha=0.12)
    for path, label, color in (
        (raw / "S02" / f"{EXAMPLE}.wav", "Raw", RAW),
        (analysis / "filtered" / f"{EXAMPLE}.wav", "Filtered", FILTERED),
    ):
        fs, pcm = wavfile.read(path, mmap=True)
        channel = pcm[:, 0] if pcm.ndim > 1 else pcm
        interval = channel[start * fs:stop * fs].astype(float) / 32768
        f, power = signal.welch(interval, fs, nperseg=fs)
        keep = f <= 600
        ax.plot(f[keep], decibels(power[keep]), color=color, lw=1.4, label=label)
    for cutoff, shift in ((BASELINE, 7), (UPPER, 7)):
        ax.axvline(cutoff, color=FILTERED, ls="--", lw=1)
        ax.annotate(f"{cutoff} Hz", (cutoff, -37), (shift, 0), textcoords="offset points",
                    color=FILTERED, weight="bold", va="center")
    ax.set(xlim=(0, 600), ylim=(-145, -30),
           xlabel="Frequency (Hz)", ylabel="Power spectral density (dBFS/Hz)")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.03), frameon=False, ncol=2)
    save(fig, output / "08-filter-band.png")


def condition_quality(recordings, windows):
    """Aggregate the existing screen without treating windows as independent."""
    grouped = defaultdict(list)
    reasons = defaultdict(Counter)
    for row in recordings:
        grouped[row["posture"], row["placement"]].append(row)
    condition_for = {r["recording"]: (r["posture"], r["placement"]) for r in recordings}
    for window in windows:
        reasons[condition_for[window["recording"]]][window["screen_reason"]] += 1

    summary = []
    for posture, placement in CONDITIONS:
        rows = grouped[posture, placement]
        tested = sum(int(r["windows_tested"]) for r in rows)
        if not tested:
            continue
        passed = sum(int(r["windows_pass"]) for r in rows)
        summary.append({
            "posture": posture, "placement": placement, "recordings": len(rows),
            "windows_tested": tested, "windows_passed": passed,
            "window_pass_pct": 100 * passed / tested,
            "eligible_recordings": sum(int(r["windows_pass"]) >= 2 for r in rows),
            "strong_recordings": sum(r["quality"] == STRONG for r in rows),
            "weak_periodicity_windows": reasons[posture, placement]["Weak periodicity"],
            "windows_passed_15_hz": sum(int(r["windows_pass_15_hz"]) for r in rows),
            "windows_passed_35_hz": sum(int(r["windows_pass_35_hz"]) for r in rows),
        })
    return sorted(summary, key=lambda r: r["window_pass_pct"], reverse=True)


def quality_figure(rows, participant_count, output):
    """Show the window ranking and the two recording-level counts side by side."""
    best = rows[0]
    best_condition = f'{best["posture"]} at the {best["placement"].lower()}'
    title = "Window pass rates by recording condition"
    if len(rows) > 1 and best["window_pass_pct"] > rows[1]["window_pass_pct"]:
        title = f"{best_condition} had the highest window pass rate"
    fig = new_figure(
        title,
        f"{participant_count} participants across {len(rows)} conditions",
        "A recording was eligible with ≥2 passing windows. Strong required ≥4 passes and ≥75% passing.",
    )
    ax = fig.add_axes((0.21, 0.19, 0.48, 0.55))
    numbers = fig.add_axes((0.735, 0.19, 0.21, 0.55), sharey=ax)
    numbers.axis("off")
    y = np.arange(len(rows))
    labels = [r["posture"] + " · " + r["placement"] for r in rows]
    colors = [FILTERED, "#5c8b87", "#7d99a2", "#78558b"]
    ax.barh(y, [r["window_pass_pct"] for r in rows], height=0.58, color=colors[:len(rows)])
    for i, r in enumerate(rows):
        ax.text(r["window_pass_pct"] + 1.7, i,
                f'{r["windows_passed"]}/{r["windows_tested"]}  ({r["window_pass_pct"]:.1f}%)',
                va="center", fontsize=12)
        numbers.text(0.22, i, f'{r["eligible_recordings"]}/{r["recordings"]}',
                     va="center", ha="center", fontsize=13)
        numbers.text(0.78, i, f'{r["strong_recordings"]}/{r["recordings"]}',
                     va="center", ha="center", fontsize=13)
    numbers.text(0.22, 1.03, "Eligible", transform=numbers.transAxes, ha="center",
                 fontsize=12, weight="bold")
    numbers.text(0.78, 1.03, "Strong", transform=numbers.transAxes, ha="center",
                 fontsize=12, weight="bold")
    ax.set_yticks(y, labels, fontsize=12)
    ax.set(ylim=(len(rows) - 0.55, -0.45), xlim=(0, 105),
           xticks=range(0, 101, 20), xlabel="Passing windows (%)")
    ax.grid(axis="y", visible=False)
    save(fig, output / "09-quality-by-condition.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, help="Folder containing the original WAVs")
    parser.add_argument("analysis", type=Path, help="Folder produced by analyze_pcg.py")
    args = parser.parse_args()
    with (args.analysis / "recordings.csv").open(newline="", encoding="utf-8") as file:
        recordings = list(csv.DictReader(file))
    with (args.analysis / "windows.csv").open(newline="", encoding="utf-8") as file:
        windows = list(csv.DictReader(file))
    example = next(r for r in recordings if r["recording"] == EXAMPLE)
    output = args.analysis / "key-figures"
    output.mkdir(exist_ok=True)
    waveform_figure(args.analysis, example, output)
    filter_figure(args.raw, args.analysis, example, output)
    summary = condition_quality(recordings, windows)
    write_csv(args.analysis / "condition_quality.csv", summary)
    if not summary:
        parser.error("No screened windows were found in recordings.csv.")
    quality_figure(summary, len({r["participant"] for r in recordings}), output)


if __name__ == "__main__":
    main()
