# Experiment 19: Chinese cohort reprocessed from the public raw recordings

Written on 24 December 2026, before any decoding, partition or physiology result of this experiment was computed.
Known beforehand: the stored results for the provider-cleaned epochs (25 participants), and a check on mirror-exercise
recordings of S216, S229 and S230 that suggested the 24-Hz line comes from resampling with a DC offset present.

## Data
figshare 28831730 v2, files S2xx_MI1.. (motor imagery; left, right, both hands mixed within a session). All 28 released
participants, all available MI sessions (S201: MI2-4; S213: MI1-6; others MI1-4). Every file checked against the CRC in the archive.
S2xx_Image_* files are mirror exercises and are not used.
All left (code 1) and right (code 2) trials whose -1.5 to 4.0 s window lies inside the recording and is finite are kept.
No trial is rejected by hand, no ICA is applied. Nothing is tuned on the results.

## Two versions, identical except for the order of two steps
- ResampleFirst (order of the provider script): resample 1000 to 512 Hz, then high-pass.
- OffsetFirst: high-pass at 1000 Hz, then resample to 512 Hz.
Resampling: the anti-aliasing filter of EEGLAB pop_resample (Kaiser, beta 5, cut-off 0.9, transition 0.2, order 4004, DC padding).
High-pass: 0.5 Hz, Butterworth order 2 applied forwards and backwards, after subtraction of the channel mean.
Reference: average of the 59 channels. A channel is left out of the average if the log of its 1-40 Hz standard deviation is
more than 5 robust standard deviations (1.4826 x MAD) from the median channel in that recording. Channels are not interpolated.
Then the paper's own common preprocessing: seven electrodes, 0.5-3.5 s, 100 Hz, 4-40 Hz.

## Analyses
A. Origin of the 24-Hz component. In both versions: 24-Hz line amplitude, IRASA excess at 24 Hz at C3/C4. In the 25 participants
   with provider-cleaned epochs: match cleaned to raw trials by signal correlation, then relate cleaned 24-Hz amplitude to the raw
   DC offset of the same trial and channel, with 20, 22, 26 and 28 Hz as controls.
B. Partitions: Auto-K and K=2 learners in both versions, same trials and folds; fallback rate, boundary.
C. Decoding, 10 x 5 stratified folds (seed rule of Experiment 7): all ten methods of table 2 in OffsetFirst; the methods without
   iterative decomposition also in ResampleFirst. Participant is the unit.
D. Reliance of the K=2 decoder (single-mode refits; grouped permutation, 64 draws), OffsetFirst and ResampleFirst.
E. Physiology, OffsetFirst: right-hand beta contrast C3-C4, baseline -0.75 to -0.25 s, task 0.5 to 2.5 s, repeat 1, held-out
   folds; preservation error of adaptive, 13-Hz, 18-Hz and power-quantile boundaries, as in Experiments 11 and 13.
F. Zero-shot transfer between China and Austria/Netherlands with OffsetFirst data, if the source code permits an exact replay
   of the stored result first.

Primary comparison: OffsetFirst minus ResampleFirst (same trials). Comparison with the stored results on the 25 participants is
secondary, because the provider also removed trials and ICA components. All 28 are reported, and the 25 separately.
The stored results are kept and reported whatever this experiment shows.