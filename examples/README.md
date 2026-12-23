# Examples

Run the default synthetic scene (24 GHz, 128 range bins x 64 pulses,
3 moving targets, 3 static clutter points stronger than any target):

```sh
make demo        # or: ./radar-doppler demo
make validate    # check detections against the embedded truth
```

`demo` writes three CSVs into `examples/output/`, all produced by the
C program itself:

| File | Contents |
| --- | --- |
| `range_doppler.csv` | Range-Doppler power map in dB; first row is the range axis, first column the velocity axis |
| `cfar_threshold.csv` | Per-cell CA-CFAR threshold in dB (same layout, `-80` where no threshold applies) |
| `detections.csv` | One row per detection: bins, range, velocity, power, threshold, SNR |

`demo.txt` in the same folder is the captured console output of the
reference run (seed 20261223). Regenerate the README preview from the
CSVs with:

```sh
python3 tools/make_preview.py
```

Try other noise realisations and false-alarm settings:

```sh
./radar-doppler detect --seed 7 --sigma 0.25 --pfa 1e-5
./radar-doppler detect --seed 123 --out /tmp/rdp-out
```
