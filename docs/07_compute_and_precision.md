# Work, storage and precision of the live version

This page belongs to additional software work. It is not part of the article and has not been peer reviewed. **No chip version (FPGA or other) exists.** Delay on hardware, power, energy and the logic and memory blocks of a chip have not been measured.

## Work and storage

```
python python/live_and_networks/operation_count.py results/live_and_networks/operation_count.csv --check
```

Assumptions: 7 sensors, 100 samples a second, filters of 101 values for each mode, a window of 300 samples, 10 answers a second, 4 weighted signals for each mode, and a 4 to 40 Hz filter with two second-order sections.

| | Two modes | Nine modes |
|---|---:|---:|
| **Program (`python/tsgcewd/live.py`)**, multiplications a second | 340,480 | 1,507,660 |
| of these: mode filters | 141,400 | 636,300 |
| of these: sensor weights on the whole window | 168,000 | 756,000 |
| of these: squares for the variance | 24,000 | 108,000 |
| of these: 4 to 40 Hz filter | 7,000 | 7,000 |
| of these: decoder weights | 80 | 360 |
| divisions and logarithms a second | 320 and 80 | 1,440 and 360 |
| stored numbers | 5,230 | 20,917 |
| estimated storage with 16 bits per number | 10.5 KB | 41.8 KB |
| **Leaner design, not built**, multiplications a second | 155,760 | 676,420 |
| stored numbers | 3,446 | 12,889 |
| estimated storage with 16 bits per number | 6.9 KB | 25.8 KB |

- The program applies the sensor weights to all 300 samples of the window for every answer. The leaner design would apply them once to each new sample, store the weighted samples and keep running sums for the variance.
- `--check` runs the program on simulated signals and repeats one second of it with numbers that count their own operations. The count equals the calculation (340,480 multiplications, 320 divisions, 80 logarithms, 5,230 stored numbers), and the answers equal those of the program.
- 1 KB is 1,000 bytes. The storage holds the filter values and states, the input of the filters, the filtered signals of one window, the sensor weights and the classifier. The CSV file lists every part. Working memory, program code and wider intermediate sums are not included. The Python program uses 64 bits for each number.
- With a fixed classifier, the number of steps does not depend on the signal. It depends on the number of modes, which is set during calibration.

## Whole-number arithmetic

```
python python/live_and_networks/low_precision.py DATA WORKER WORKERS OUT
```

94 participants, first repeat of the five folds, 13,553 test trials, learner version 1.1, filters of the live version (applied here without delay to complete trials). `SameDecisions` in `results/live_and_networks/low_precision_per_participant.csv` counts the decisions that equal those with 64 bits.

| Bits | Same decision | Balanced accuracy |
|---:|---:|---:|
| 64 | 100% | 62.19% |
| 16 | 99.92% (13,542) | 62.23% |
| 12 | 99.54% (13,490) | 62.33% |
| 10 | 98.10% (13,295) | 62.22% |
| 8 | 91.61% (12,416) | 62.21% |
| 6 | 72.14% (9,777) | 58.97% |

- Rounded to whole numbers: samples, filter values, filtered signals, sensor weights, features and decoder weights.
- Full precision: calibration, the convolution (by FFT, then rounded), rescaling, variance, logarithm, standardisation, the final sum and the 4 to 40 Hz filter.
- The simulation therefore shows how much precision the decisions need. It does not reproduce a chip bit by bit.
- In 348 of the 470 folds (74%) the learner chose two modes; the largest number was nine.

## Time

| Measurement | Value | Source |
|---|---|---|
| Learning from one person, one processor core, four people | 0.019 to 0.138 s | `learning_time.csv` |
| One update of the live version, replayed recordings, 118 people, laptop | 1.3 ms (median) | `replay_per_participant.csv` |
| Decision after the start of an attempt | 4.0 s: 0.5 s start, 3 s window, 0.5 s filter delay | `python/tsgcewd/live.py` |
| Delay of a complete device | not measured | |

The times of the article (median 103 ms for training and 0.87 ms for one complete trial) were measured with the MATLAB programs on 94 people, offline.