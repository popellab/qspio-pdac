# Investigations

One-off scripts. None is a stage of the campaign, and nothing downstream reads
what they write.

They were written to answer a question about a pool or an emulator that was
live at the time, and their conclusions are already in the prose of
`../README.md`. They are kept because the question recurs when a pool is
redrawn, and rewriting the measurement is more work than reading it.

| | asks |
|---|---|
| `centre_check.py` | is the fit reading the emulator where the emulator was trained? |
| `radius_sweep.py` | readout spread against distance from the training centre, in 271 dimensions |
| `effective_dim.py` | how many of the 271 parameters does the emulator's map actually depend on? |
| `sim_spread.py` | is a readout IQR of ten log units the emulator's doing, or the model's? |
| `omega_sensitivity.py` | `d log IQR_r / d log omega`: what an emulator's IQR shortfall costs omega |
| `bias_translate.py` | what the emulator's error costs, in the units the answer is reported in |
| `path_ab.py` | same theta, both composition paths; then same path, both theta sets |
| `status_screen.py` | does the fit's cloud consist of patients the simulator would refuse? |

`hr_metric.py` is **not** here: it writes `hr_metric.npz`, which stage 4 reads
when `train_emulator.py` is given `--hr-metric`, so it is an input to the
campaign rather than a question about it.

Run them from the repo root, as `python workflows/campaign/investigations/<name>.py`.
