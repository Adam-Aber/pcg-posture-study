"""Estimate S1/S2 peaks and acoustic SNR in a screened PCG window.

The timing-based approach is informed by Jaros et al. (2023),
https://doi.org/10.1038/s41598-023-41102-8. Giordano et al. (2021),
https://doi.org/10.3390/s21217246, motivate using a quieter interval as the
background reference. See docs/methods-and-citations.md for project settings
and limitations. Peak identities are inferred without an ECG reference.
"""

import numpy as np
from scipy.signal import find_peaks

MEASURES = ("s1_rms_fs", "s2_rms_fs", "s1_s2_ratio", "sound_rms_dbfs", "snr_estimate_db")


def paired_peaks(envelope, rate, period):
    """Find a chain of cycles with a short S1→S2 and longer S2→S1 interval.

    An edge between two S1 candidates contains an eligible S2 peak. Score
    each edge by cycle length, split timing, and prominence. Maximize the
    number of complete cycles before using the score to resolve alternatives.
    """
    scale = np.quantile(envelope, 0.95)
    if scale <= 0:
        return []
    peaks, props = find_peaks(envelope, distance=round(0.11 * rate), prominence=0.075 * scale)
    times = peaks / rate
    prominence = np.minimum(props["prominences"] / scale, 1)
    length = np.zeros(len(peaks), dtype=int)
    cost = np.zeros(len(peaks))
    predecessors = {}
    for i, t in enumerate(times):
        if t < 0.05:
            continue
        # A cycle must agree with the independent window autocorrelation.
        first, last = np.searchsorted(times, (t + 0.80 * period, t + 1.20 * period))
        for j in range(first, last):
            duration = times[j] - t
            short = times[i + 1:j] - t
            valid = np.flatnonzero(
                (short >= max(0.16, 0.23 * duration))
                & (short <= min(0.42, 0.46 * duration))
                & (duration - short >= 0.23)
            ) + i + 1
            if not len(valid):
                continue
            # Timing determines orientation. Peak height cannot assign S1 vs S2.
            scores = abs((times[valid] - t) / duration - 0.36) - 0.12 * prominence[valid]
            which = np.argmin(scores)
            penalty = scores[which] + abs(duration / period - 1) - 0.06 * prominence[i]
            if (length[i] + 1, -(cost[i] + penalty)) > (length[j], -cost[j]):
                length[j], cost[j] = length[i] + 1, cost[i] + penalty
                predecessors[j] = i, valid[which]

    if not predecessors:
        return []
    end = max(predecessors, key=lambda j: (length[j], -cost[j]))
    cycles = []
    while end in predecessors:
        start, middle = predecessors[end]
        cycles.append((float(times[start]), float(times[middle]), float(times[end])))
        end = start
    cycles.reverse()
    return cycles


def measure_cycles(samples, envelope, sample_rate, envelope_rate, candidate_bpm):
    """Return measurements for accepted cycles using times relative to the window.

    Compare average power in the two 80 ms sound intervals with power in the
    middle 40% of the following longer gap. This is a within-recording SNR
    estimate. Other sounds and residual motion can enter the reference.
    """
    period = 60 / candidate_bpm
    cycles = paired_peaks(envelope[::sample_rate // envelope_rate], envelope_rate, period)
    expected = max(1, int(len(samples) / (sample_rate * period)) - 1)
    if len(cycles) < max(3, (expected + 1) // 2):
        return []

    def power(start, stop):
        section = samples[round(start * sample_rate):round(stop * sample_rate)]
        return float(np.mean(section ** 2))

    beats = []
    for s1, s2, next_s1 in cycles:
        first, second = power(s1 - 0.04, s1 + 0.04), power(s2 - 0.04, s2 + 0.04)
        gap = next_s1 - s2
        background = power(s2 + 0.3 * gap, s2 + 0.7 * gap)
        if min(first, second, background) <= 0:
            continue
        sound = (first + second) / 2
        beats.append({
            "s1_s": s1, "s2_s": s2, "next_s1_s": next_s1,
            "s1_rms_fs": np.sqrt(first).item(), "s2_rms_fs": np.sqrt(second).item(),
            "s1_s2_ratio": np.sqrt(first / second).item(),
            "sound_rms_dbfs": np.log10(sound).item() * 10,
            "snr_estimate_db": np.log10(sound / background).item() * 10,
        })
    return beats if len(beats) >= max(3, (expected + 1) // 2) else []
