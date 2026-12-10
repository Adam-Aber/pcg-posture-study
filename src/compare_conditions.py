#!/usr/bin/env python3
"""Summarize the 2 × 2 pilot using the participant as the unit of analysis.

Data, descriptive statistics, and software citations: docs/methods-and-citations.md.

Run after analyze_pcg.py: python src/compare_conditions.py results
The inputs are recording-level RMS and spectral features. Beat annotations
would be required for a separate S1/S2 amplitude-ratio analysis.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from analyze_pcg import CONDITIONS, write_csv

RMS = "filtered_rms_dbfs"
HIGH_BAND = "power_100_to_200_hz_pct"
METRICS = (
    (RMS, "Filtered RMS amplitude", "Difference (dB)"),
    (HIGH_BAND, "100–200 Hz share of 25–400 Hz power", "Difference (percentage points)"),
)
CONTRASTS = (
    ("pulmonic_posture", "Pulmonic\nSitting − supine"),
    ("apex_posture", "Apex\nSitting − supine"),
    ("mean_posture", "Average across sites\nSitting − supine"),
    ("posture_by_placement", "Posture × placement\nApex change − pulmonic change"),
)
PARTICIPANT_COLUMNS = ("participant", "metric", "contrast", "difference")


def participant_conditions(recordings, min_passes):
    """Take the median of eligible repeats, separately for each study cell.

    Eligibility requires the same screened window for both features. Keep an
    explicit row for every participant × condition, including empty cells.
    """
    grouped = defaultdict(list)
    for row in recordings:
        grouped[row["participant"], row["posture"], row["placement"]].append(row)

    conditions = []
    for participant in sorted({row["participant"] for row in recordings}):
        for posture, placement in CONDITIONS:
            repeats = grouped.get((participant, posture, placement), [])
            eligible = [
                (20 * np.log10(float(row["selected_filtered_rms_fs"])),
                 float(row["selected_100_to_200_hz_pct"]))
                for row in repeats
                if int(row["windows_pass"]) >= min_passes
                and float(row["selected_filtered_rms_fs"] or 0) > 0
                and row["selected_100_to_200_hz_pct"] != ""
            ]
            conditions.append({
                "participant": participant, "posture": posture, "placement": placement,
                "recorded_repeats": len(repeats), "eligible_repeats": len(eligible),
                RMS: float(median(rms for rms, _ in eligible)) if eligible else None,
                HIGH_BAND: median(band for _, band in eligible) if eligible else None,
            })
    return conditions


def participant_contrasts(conditions):
    """Compute posture and interaction contrasts for complete participants.

    The posture contrast is sitting minus supine. Give both sites equal
    weight for the average and subtract their changes for the interaction.
    """
    by_participant = defaultdict(dict)
    for row in conditions:
        by_participant[row["participant"]][row["posture"], row["placement"]] = row

    comparisons = []
    for participant, cells in sorted(by_participant.items()):
        if any(cells[condition]["eligible_repeats"] == 0 for condition in CONDITIONS):
            continue
        for metric, _, _ in METRICS:
            pulmonic = cells["Sitting", "Pulmonic"][metric] - cells["Supine", "Pulmonic"][metric]
            apex = cells["Sitting", "Apex"][metric] - cells["Supine", "Apex"][metric]
            values = pulmonic, apex, (pulmonic + apex) / 2, apex - pulmonic
            for (contrast, _), value in zip(CONTRASTS, values):
                comparisons.append({
                    "participant": participant, "metric": metric,
                    "contrast": contrast, "difference": value,
                })
    return comparisons


def contrast_summary(comparisons, participant_count, min_passes):
    """Report the participant median, observed range, and sign counts."""
    grouped = defaultdict(list)
    for row in comparisons:
        grouped[row["metric"], row["contrast"]].append(row["difference"])
    summary = []
    for metric, _, _ in METRICS:
        for contrast, _ in CONTRASTS:
            values = grouped[metric, contrast]
            summary.append({
                "metric": metric, "contrast": contrast, "minimum_passing_windows": min_passes,
                "participants_available": participant_count, "participants_complete": len(values),
                "median_difference": median(values) if values else None,
                "min_difference": min(values, default=None), "max_difference": max(values, default=None),
                "positive": sum(value > 0 for value in values),
                "negative": sum(value < 0 for value in values),
                "zero": sum(value == 0 for value in values),
            })
    return summary


def contrast_figure(comparisons, summary, participants_available, path):
    """Plot all paired participant contrasts with a diamond at each median."""
    participants = sorted({row["participant"] for row in comparisons})
    offsets = dict(zip(participants, np.linspace(-0.15, 0.15, len(participants))))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.65), sharey=True)
    fig.subplots_adjust(left=0.205, right=0.98, bottom=0.15, top=0.77, wspace=0.20)
    fig.text(0.06, 0.94, "Posture contrasts by sensor placement",
             fontsize=17, fontweight="bold")
    subtitle = f"{len(participants)} of {participants_available} complete participants · "
    subtitle += "dots = participants, diamonds = medians" if participants else "no contrasts available"
    fig.text(0.06, 0.87, subtitle, fontsize=10)
    for ax, (metric, title, xlabel) in zip(axes, METRICS):
        for i, (contrast, _) in enumerate(CONTRASTS):
            selected = [r for r in comparisons if (r["metric"], r["contrast"]) == (metric, contrast)]
            ax.scatter([r["difference"] for r in selected],
                       [i + offsets[r["participant"]] for r in selected],
                       color="#1e8175", alpha=0.85, s=22, zorder=3)
            center = next(r["median_difference"] for r in summary
                          if (r["metric"], r["contrast"]) == (metric, contrast))
            if center is not None:
                ax.scatter(center, i, color="#1c2f40", s=32, marker="D", zorder=4)
        ax.axvline(0, color="#6a7986", lw=1, linestyle="--")
        ax.set_yticks(range(len(CONTRASTS)), [label for _, label in CONTRASTS])
        ax.set_ylim(len(CONTRASTS) - 0.55, -0.45)
        ax.grid(axis="y", visible=False)
        ax.set_xlabel(xlabel)
        ax.set_title(title, fontsize=11, loc="left", fontweight="bold")
    fig.savefig(path, dpi=185)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path, help="Folder produced by analyze_pcg.py")
    parser.add_argument("--min-passing-windows", type=int, default=2,
                        help="Require this many passed windows per repeat (default: 2)")
    args = parser.parse_args()
    if args.min_passing_windows < 1:
        parser.error("--min-passing-windows must be at least 1")
    with (args.analysis / "recordings.csv").open(newline="", encoding="utf-8") as file:
        recordings = list(csv.DictReader(file))
    if not recordings or "selected_filtered_rms_fs" not in recordings[0]:
        parser.error("Run the current analyze_pcg.py on the WAVs to generate recording features.")

    conditions = participant_conditions(recordings, args.min_passing_windows)
    comparisons = participant_contrasts(conditions)
    total = len({r["participant"] for r in recordings})
    summary = contrast_summary(comparisons, total, args.min_passing_windows)
    write_csv(args.analysis / "participant_conditions.csv", conditions)
    write_csv(args.analysis / "participant_contrasts.csv", comparisons, PARTICIPANT_COLUMNS)
    write_csv(args.analysis / "contrast_summary.csv", summary)
    figures = args.analysis / "key-figures"
    figures.mkdir(exist_ok=True)
    contrast_figure(comparisons, summary, total, figures / "04-posture-contrasts.png")


if __name__ == "__main__":
    main()
