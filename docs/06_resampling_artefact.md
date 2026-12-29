# 6. The 24-Hz resampling artefact

**What happens.** A DC-coupled amplifier records a constant offset that can be much larger than the EEG. If the signal is resampled before this offset is removed, a small part of the offset appears at a new frequency. From 1000 to 512 Hz this frequency is |1000 - 2 x 512| = **24 Hz**, in the middle of the beta band.

**How we know.** (1) The frequency follows from the two sampling rates. (2) In the public data, the 24-Hz amplitude follows the offset of the raw recording (median rank correlation 0.77 over 25 participants; between -0.01 and 0.01 at the control frequencies). (3) When the offset is removed first, and nothing else is changed, the line disappears: the excess at 24 Hz falls from 12.6 to 1.6 dB.

**What it is not.** It is not brain activity, and it says nothing about the participants or their country.

**How to avoid it.** Remove the offset, or apply a high-pass filter, *before* resampling. Then look at the spectrum for narrow lines that have the same frequency in most participants.

Try it on a simulated signal:

```
python examples/demo_resampling_artefact.py
```