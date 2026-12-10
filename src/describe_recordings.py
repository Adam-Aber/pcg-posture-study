#!/usr/bin/env python3
"""Describe measured frequency content and repeat-to-repeat variation.

Data, Welch's spectral method, and software citations: docs/methods-and-citations.md.

Run after analyze_pcg.py: python src/describe_recordings.py results
The recording is the unit for spectral summaries. A participant in a single
posture and placement is the unit for repeat spread. These are descriptive
measurements, with one selected interval contributing per recording.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from analyze_pcg import CONDITIONS, FILTERED, INK, POWER_BANDS, write_csv

MIN_PASSES = 2
FREQUENCY_FIELDS = [f"selected_{low}_to_{high}_hz_pct" for low, high in POWER_BANDS]
REPEAT_METRICS = (
    ("candidate_bpm", "Cycle rate", "bpm"),
    ("selected_filtered_rms_fs", "Filtered RMS", "dB"),
    ("selected_spectral_centroid_hz", "Spectral centroid", "Hz"),
)


def describe_frequency(eligible):
    """Summarize shares of raw 25–400 Hz power in each selected interval."""
    shares = np.array([[float(row[field]) for field in FREQUENCY_FIELDS] for row in eligible])
    bands = (*POWER_BANDS, (25, 100))
    values = (*shares.T, shares[:, 0] + shares[:, 1])
    rows = []
    for (low, high), measurements in zip(bands, values):
        minimum, q1, median, q3, maximum = np.percentile(measurements, [0, 25, 50, 75, 100])
        rows.append({
            "lower_hz": low, "upper_hz": high, "recordings": len(eligible),
            "min_pct": float(minimum), "q1_pct": float(q1), "median_pct": float(median),
            "q3_pct": float(q3), "max_pct": float(maximum),
        })
    return rows


def describe_repeats(recordings, eligible):
    """Summarize repeats within each participant, posture, and site.

    Compute maximum minus minimum across eligible repeats. Convert RMS to
    dBFS before taking its spread so a difference represents an amplitude
    ratio. A group with fewer than two eligible repeats has no spread.
    """
    recorded = defaultdict(int)
    measurements = defaultdict(list)
    for row in recordings:
        recorded[row["participant"], row["posture"], row["placement"]] += 1
    for row in eligible:
        measurements[row["participant"], row["posture"], row["placement"]].append(row)

    rows = []
    for participant in sorted({row["participant"] for row in recordings}):
        for posture, placement in CONDITIONS:
            key = participant, posture, placement
            repeats = measurements.get(key, [])
            summary = {
                "participant": participant, "posture": posture, "placement": placement,
                "recorded_repeats": recorded[key], "eligible_repeats": len(repeats),
            }
            for field, _, unit in REPEAT_METRICS:
                values = np.array([float(row[field]) for row in repeats])
                if unit == "dB":
                    values = 20 * np.log10(values)
                name = field.removeprefix("selected_").removesuffix("_fs")
                summary[f"{name}_median"] = float(np.median(values)) if len(values) else None
                summary[f"{name}_spread"] = float(np.ptp(values)) if len(values) >= 2 else None
            rows.append(summary)
    return rows


def frequency_figure(rows, path):
    """Show recording medians and middle halves of the four power shares."""
    fig, ax = plt.subplots(figsize=(9.0, 4.65))
    fig.subplots_adjust(left=0.15, right=0.96, top=0.73, bottom=0.19)
    fig.text(0.10, 0.91, "Where the recorded power is concentrated",
             fontsize=18, fontweight="bold")
    combined = rows[-1]
    fig.text(0.10, 0.84,
             f"25–100 Hz held a median {combined['median_pct']:.1f}% of the 25–400 Hz power",
             fontsize=11)
    bands = rows[:-1]
    for y, row in enumerate(bands):
        ax.hlines(y, row["q1_pct"], row["q3_pct"], color=FILTERED, alpha=0.55, lw=4)
        ax.scatter(row["median_pct"], y, color=FILTERED, s=43, zorder=3)
        ax.annotate(f"{row['median_pct']:.2f}%", (row["q3_pct"], y),
                    xytext=(8, 0), textcoords="offset points", va="center")
    ax.set_yticks(range(len(bands)), [f"{r['lower_hz']}–{r['upper_hz']} Hz" for r in bands])
    ax.set(xlim=(-2, 102), xticks=range(0, 101, 20), ylim=(len(bands) - 0.55, -0.45),
           xlabel="Share of 25–400 Hz power (%)")
    ax.grid(axis="y", visible=False)
    fig.text(0.15, 0.045, f"{combined['recordings']} recordings · dots show medians, lines show the middle 50%",
             fontsize=10)
    fig.savefig(path, dpi=185)
    plt.close(fig)


def repeat_figure(rows, path):
    """Plot spreads for equally sized groups with three eligible repeats."""
    complete = [row for row in rows if row["eligible_repeats"] == row["recorded_repeats"] == 3]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 4.2))
    fig.subplots_adjust(left=0.09, right=0.97, top=0.70, bottom=0.20, wspace=0.36)
    fig.text(0.09, 0.91, "Variation across three repeat recordings",
             fontsize=18, fontweight="bold")
    fig.text(0.09, 0.83, f"{len(complete)} complete participant–condition sets · one dot per set",
             fontsize=11)
    spread_fields = ("candidate_bpm_spread", "filtered_rms_spread", "spectral_centroid_hz_spread")
    for ax, (_, title, unit), field in zip(axes, REPEAT_METRICS, spread_fields):
        spreads = sorted(row[field] for row in complete)
        ax.set_title(title, fontsize=11, loc="left", fontweight="bold")
        ax.set(yticks=[], ylim=(-0.37, 0.37), xlabel=f"Largest − smallest ({unit})")
        ax.spines["left"].set_visible(False)
        if spreads:
            offsets = np.resize([0.0, 0.09, -0.09, 0.17, -0.17], len(spreads))
            ax.scatter(spreads, offsets, color=FILTERED, alpha=0.72, s=27, zorder=3)
            center = np.median(spreads)
            ax.axvline(center, ymax=0.76, color=INK, ls="--", lw=1.1)
            upper = max(spreads) * 1.15 or 1
            ax.set_xlim(-0.02 * upper, upper)
            ax.text(0.04, 0.89, f"Median {center:.2f} {unit}", transform=ax.transAxes)
        else:
            ax.text(0.04, 0.89, "No complete sets", transform=ax.transAxes)
    fig.savefig(path, dpi=185)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path, help="Folder produced by analyze_pcg.py")
    args = parser.parse_args()
    with (args.analysis / "recordings.csv").open(newline="", encoding="utf-8") as file:
        recordings = list(csv.DictReader(file))
    if not recordings or not all(field in recordings[0] for field in FREQUENCY_FIELDS):
        parser.error("Run the current analyze_pcg.py on the WAVs to populate the power bands.")

    required = (*FREQUENCY_FIELDS, *(field for field, _, _ in REPEAT_METRICS))
    eligible = [
        row for row in recordings
        if int(row["windows_pass"]) >= MIN_PASSES
        and all(row[field] != "" for field in required)
        and float(row["selected_filtered_rms_fs"]) > 0
    ]
    if not eligible:
        parser.error("No recordings have at least two passing windows and all measured features.")
    frequency_rows = describe_frequency(eligible)
    repeat_rows = describe_repeats(recordings, eligible)
    write_csv(args.analysis / "frequency_summary.csv", frequency_rows)
    write_csv(args.analysis / "repeatability.csv", repeat_rows)
    figures = args.analysis / "key-figures"
    figures.mkdir(exist_ok=True)
    frequency_figure(frequency_rows, figures / "05-frequency-content.png")
    repeat_figure(repeat_rows, figures / "06-repeat-spread.png")


if __name__ == "__main__":
    main()
