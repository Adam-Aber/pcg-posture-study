# Measurement protocol

This document describes how the 72 PCG recordings in `data/raw/` were collected. Participant details and the recording order of each session are in [`data/participants.csv`](../data/participants.csv), and every recording is listed in [`data/measurement_log.csv`](../data/measurement_log.csv).

## Design

- Repeated-measures 2 × 2 design: every participant was recorded in all combinations of posture (supine, sitting) and sensor placement (pulmonic, apex).
- Six participants (S01–S06). The course guideline suggests at least ten; the course instructor approved a final sample of six.
- Three recordings of about 30 s per condition, giving 12 recordings per participant and 72 in total. The instructor also approved the 30 s recording length.
- The order of conditions differed between participants. Three participants started sitting and three started supine. The order used in each session is listed in `participants.csv`.

## Equipment and settings

- Handmade phonocardiography sensor connected to a laptop running Windows Sound Recorder.
- Recordings saved as WAV files: 48 kHz, 16-bit PCM, two channels carrying identical signals.
- The same equipment and settings were used for every recording.

## Sensor placement

Both sites were located by counting rib spaces down from the sternal angle (the horizontal ridge on the breastbone, level with the 2nd rib). "Left" means the participant's left.

| Site | Location | Expected character |
| --- | --- | --- |
| Pulmonic (`pul`) | 2nd left intercostal space, at the left sternal border | Cardiac base; S2 generally prominent |
| Apex (`apx`) | 5th left intercostal space, midclavicular line | Mitral area; S1 generally prominent |

The apex position was confirmed by feeling the apex beat before the sensor was placed.

## Procedure for each session

1. Record the participant's anonymous ID, sex and age.
2. Place the participant in the first posture of their order and locate the first site.
3. Before each condition, make a short test recording to confirm that the sensor is well placed and that a regular pair of peaks (S1, S2) is visible for every heartbeat. Discard the test recording.
4. Record three consecutive recordings of about 30 s at that site. The sensor stays in place between the three repeats; it is moved only when changing to the other site.
5. Move the sensor to the other site and repeat steps 3 and 4.
6. After every change of posture, wait about 1 min before recording so that the movement does not affect the signal.
7. Participants breathe normally and stay still and quiet during each recording.

## File naming

Files follow `S##_POSTURE_SITE_r#.wav`:

- `S##`: participant ID (S01–S06)
- `POSTURE`: `sup` (supine) or `sit` (sitting)
- `SITE`: `pul` (pulmonic) or `apx` (apex)
- `r#`: repeat number (1–3)

Recordings are stored in one folder per participant. The S04 apex files were originally saved as `apex` and renamed to `apx` to match the convention.

## Known deviations and limitations

- The three repeats of a condition were recorded with the sensor left in place, so they show consistency at a fixed placement but not the variability of re-placing the sensor.
- The order of conditions was not fully counterbalanced: S01 and S02 followed the same order, and the order of sites within each posture was not balanced.
- No synchronized ECG and no separate background-noise recording were made.
- The sensor's frequency response and gain were not characterized.
- Clipping occurred in three recordings (S04 sitting pulmonic repeats 1 and 2, S06 sitting apex repeat 1); see the notes column of `measurement_log.csv`.
