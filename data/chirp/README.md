# Chirp input data

`acoustic_sweep_chirp_5mtm.mat` contains the 5 mT/m acoustic sweep excitation
waveform vector exported from the scanner sequence used for the acoustic FRF
measurement. It was imported from the historical `Gradwave.mat` variable `Gradwave`
without changing numerical samples; the release file uses `gradient_mtm` and
`sample_interval_s` for self-contained, relative-path loading. The vector has 99,961
samples on a 10 us raster.

`vibration_sweep_chirp_25mtm.mat` contains the 25 mT/m vibration sweep excitation
waveform vector exported from the scanner sequence used for the vibration FRF
measurement.&#x20;

The chirp inputs are sequence excitation vectors, not microphone or accelerometer
recordings.
