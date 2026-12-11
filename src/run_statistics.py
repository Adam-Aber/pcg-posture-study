#!/usr/bin/env python3
"""Reproduce the participant-level paired analysis of the PCG recordings.

Run after analyze_pcg.py: python src/run_statistics.py results
The two-sided sign test uses SciPy binomtest. Adjust p-values within the
sound and exploratory families using Holm (1979). A random-intercept
model gives secondary estimates on the same contrasts. See
docs/methods-and-citations.md for references and analysis units.
"""

import argparse
import csv
from collections import defaultdict
from itertools import product
from math import log10
from pathlib import Path
from statistics import mean, median
import warnings

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import binomtest
from statsmodels.regression.mixed_linear_model import MixedLM

from analyze_pcg import CONDITIONS, FILTERED, INK, write_csv

OUTCOMES = {
    "s1_s2_ratio": ("median_s1_s2_ratio", "ratio units"),
    "snr_estimate_db": ("median_snr_estimate_db", "dB"),
    "sound_rms_dbfs": ("median_sound_rms_dbfs", "dB"),
    "filtered_rms_dbfs": ("median_filtered_rms_fs", "dB"),
    "acoustic_rate": ("candidate_bpm", "cycles/min"),
    "spectral_centroid_hz": ("median_spectral_centroid_hz", "Hz"),
    "power_100_to_200_hz_pct": ("median_100_to_200_hz_pct", "percentage points"),
}
SOUND_OUTCOMES = {"s1_s2_ratio", "snr_estimate_db", "sound_rms_dbfs"}
PRIMARY_OUTCOMES = ("s1_s2_ratio", "snr_estimate_db")
# Coefficients in CONDITIONS order: supine pulmonic, supine apex,
# sitting pulmonic, sitting apex.
CONTRASTS = {
    "site_average": (-0.5, 0.5, -0.5, 0.5),
    "site_supine": (-1, 1, 0, 0),
    "site_sitting": (0, 0, -1, 1),
    "posture_average": (-0.5, -0.5, 0.5, 0.5),
    "posture_pulmonic": (-1, 0, 1, 0),
    "posture_apex": (0, -1, 0, 1),
    "posture_by_placement": (1, -1, -1, 1),
}
PRIMARY_CONTRASTS = ("site_average", "posture_average", "posture_by_placement")
MIN_QUALITY_WINDOWS = 2
DIFFERENCE_FIELDS = ("outcome", "contrast", "participant", "difference")


def measurements(recordings, min_segmented):
    """Keep observable outcomes without imputing missing sound labels."""
    for row in recordings:
        if int(row["windows_pass"]) < MIN_QUALITY_WINDOWS:
            continue
        for outcome, (field, _) in OUTCOMES.items():
            if not row[field]:
                continue
            if outcome in SOUND_OUTCOMES and int(row["segmented_windows"]) < min_segmented:
                continue
            value = float(row[field])
            if outcome == "filtered_rms_dbfs":
                if value <= 0:
                    continue
                value = 20 * log10(value)
            yield outcome, row["participant"], (row["posture"], row["placement"]), value


def condition_means(values, participants):
    """Average eligible recording repeats within participant and condition."""
    cells = defaultdict(list)
    for outcome, person, condition, value in values:
        cells[outcome, person, condition].append(value)
    means = []
    for outcome, person, condition in product(OUTCOMES, participants, CONDITIONS):
        samples = cells[outcome, person, condition]
        means.append({
            "outcome": outcome, "participant": person, "posture": condition[0],
            "placement": condition[1], "repeats_used": len(samples),
            "participant_mean": mean(samples) if samples else None,
        })
    return means


def summarize_conditions(means):
    """Report each cell's median across participant means and its coverage."""
    grouped = defaultdict(list)
    for row in means:
        grouped[row["outcome"], row["posture"], row["placement"]].append(row)
    summaries = []
    for (outcome, posture, place), rows in grouped.items():
        present = [r for r in rows if r["participant_mean"] is not None]
        values = [r["participant_mean"] for r in present]
        summaries.append({
            "outcome": outcome, "unit": OUTCOMES[outcome][1], "posture": posture,
            "placement": place, "participants": len(values),
            "recordings": sum(r["repeats_used"] for r in present),
            "median_participant_mean": median(values) if values else None,
            "min_participant_mean": min(values, default=None),
            "max_participant_mean": max(values, default=None),
        })
    return summaries


def paired_tests(means, participants):
    """Compute one difference per complete pair and test its sign exactly."""
    cells = {
        (r["outcome"], r["participant"], (r["posture"], r["placement"])): r["participant_mean"]
        for r in means
    }
    tests, differences = [], []
    for outcome, (contrast, weights) in product(OUTCOMES, CONTRASTS.items()):
        terms = [(c, w) for c, w in zip(CONDITIONS, weights) if w]
        present = []
        for person in participants:
            paired = [cells[outcome, person, c] for c, _ in terms]
            if None in paired:
                continue
            difference = sum(v * w for v, (_, w) in zip(paired, terms))
            if abs(difference) < 1e-10:
                difference = 0.0
            present.append(difference)
            differences.append(dict(zip(DIFFERENCE_FIELDS, (outcome, contrast, person, difference))))

        positive = sum(v > 0 for v in present)
        negative = sum(v < 0 for v in present)
        n = positive + negative
        family = ("main_sound_contrasts" if outcome in PRIMARY_OUTCOMES
                  and contrast in PRIMARY_CONTRASTS else "additional_contrasts")
        tests.append({
            "outcome": outcome, "contrast": contrast, "unit": OUTCOMES[outcome][1],
            "family": family, "paired_participants": len(present), "non_tied_pairs": n,
            "positive": positive, "negative": negative, "ties": len(present) - n,
            "median_difference": median(present) if present else None,
            "min_difference": min(present, default=None), "max_difference": max(present, default=None),
            "sign_effect": (positive - negative) / n if n else None,
            "p_exact_two_sided": float(binomtest(positive, n).pvalue) if n else None,
            "minimum_possible_p": 2 ** (1 - n) if n else None,
            "p_holm": None,
        })

    # Holm step-down adjustment. Keep family sizes fixed even if a test is
    # unavailable, and enforce the nondecreasing adjusted sequence.
    by_family = defaultdict(list)
    for row in tests:
        by_family[row["family"]].append(row)
    for family in by_family.values():
        observed = sorted((r for r in family if r["p_exact_two_sided"] is not None),
                          key=lambda r: r["p_exact_two_sided"])
        maximum = 0.0
        for rank, row in enumerate(observed):
            maximum = max(maximum, (len(family) - rank) * row["p_exact_two_sided"])
            row["p_holm"] = min(1.0, maximum)
    return tests, differences


def design(condition):
    """Effect-code the factorial design so both levels carry equal weight."""
    posture = 0.5 if condition[0] == "Sitting" else -0.5
    site = 0.5 if condition[1] == "Apex" else -0.5
    return [1.0, posture, site, posture * site]


def mixed_estimates(values):
    """Fit a participant random intercept at the recording level as a check."""
    output = []
    cell_design = np.array([design(c) for c in CONDITIONS])
    for outcome in PRIMARY_OUTCOMES:
        selected = [(s, c, v) for measure, s, c, v in values if measure == outcome]
        people = {s for s, _, _ in selected}
        fit, status = None, "Insufficient groups or conditions"
        if len(people) >= 3 and {c for _, c, _ in selected} == set(CONDITIONS):
            model = MixedLM(np.array([v for _, _, v in selected]),
                            np.array([design(c) for _, c, _ in selected]),
                            groups=np.array([s for s, _, _ in selected]))
            status = "Fit failed or did not converge"
            for optimizer in ("lbfgs", "powell"):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    try:
                        candidate = model.fit(reml=True, method=optimizer, disp=False)
                    except (np.linalg.LinAlgError, ValueError):
                        continue
                if not candidate.converged or not np.isfinite(candidate.fe_params).all():
                    continue
                notes = sorted({str(w.message) for w in caught})
                fit = candidate
                status = f"Converged ({optimizer})" + (" | " + " | ".join(notes) if notes else "")
                if not notes:
                    break

        for contrast in PRIMARY_CONTRASTS:
            weights = np.array(CONTRASTS[contrast])
            output.append({
                "outcome": outcome, "contrast": contrast, "unit": OUTCOMES[outcome][1],
                "participants": len(people), "recordings": len(selected), "status": status,
                "mixed_effect_estimate": float(weights @ cell_design @ fit.fe_params) if fit is not None else None,
                "random_intercept_variance": float(fit.cov_re[0, 0]) if fit is not None else None,
            })
    return output


def outcome_figure(means, output):
    """Show participant means and connect paired sites within each posture."""
    fig, grid = plt.subplots(2, 2, figsize=(12, 6), sharey="row", layout="constrained")
    fig.suptitle("S1/S2 amplitude ratio and acoustic SNR estimate", fontsize=17, weight="bold")
    for row, outcome in enumerate(PRIMARY_OUTCOMES):
        for col, posture in enumerate(("Supine", "Sitting")):
            ax = grid[row, col]
            data = defaultdict(dict)
            for r in means:
                if r["outcome"] == outcome and r["posture"] == posture:
                    data[r["participant"]][r["placement"]] = r["participant_mean"]
            for cells in data.values():
                ax.plot((0, 1), [cells.get(site) for site in ("Pulmonic", "Apex")],
                        "o-", color=FILTERED, alpha=0.66)
            ax.set(xticks=(0, 1), xticklabels=("Pulmonic", "Apex"), xlim=(-0.15, 1.15))
            if row == 0:
                ax.axhline(1, ls="--", color=INK, lw=0.8)
                ax.set_title(posture)
            if col == 0:
                ax.set_ylabel("S1/S2 RMS amplitude ratio" if row == 0 else "SNR estimate (dB)")
    fig.supxlabel("Each line connects one participant’s repeat means")
    fig.savefig(output, dpi=185)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path, help="Folder produced by analyze_pcg.py")
    parser.add_argument("--min-segmented-windows", type=int, default=1)
    args = parser.parse_args()
    if args.min_segmented_windows < 1:
        parser.error("--min-segmented-windows must be at least one.")
    with (args.analysis / "recordings.csv").open(newline="", encoding="utf-8") as file:
        recordings = list(csv.DictReader(file))
    if not recordings or "median_s1_s2_ratio" not in recordings[0]:
        parser.error("Run the current analyze_pcg.py to generate the required features.")
    participants = sorted({r["participant"] for r in recordings})
    values = list(measurements(recordings, args.min_segmented_windows))
    means = condition_means(values, participants)
    tests, differences = paired_tests(means, participants)
    for filename, rows, columns in (
        ("stats_participant_means", means, None),
        ("stats_participant_differences", differences, DIFFERENCE_FIELDS),
        ("stats_condition_summary", summarize_conditions(means), None),
        ("stats_table", tests, None),
        ("mixed_effects", mixed_estimates(values), None),
    ):
        write_csv(args.analysis / f"{filename}.csv", rows, columns)
    figures = args.analysis / "key-figures"
    figures.mkdir(exist_ok=True)
    outcome_figure(means, figures / "10-heart-sound-outcomes.png")


if __name__ == "__main__":
    main()
