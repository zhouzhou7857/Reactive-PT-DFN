# DFN3 baseline example

This example models gypsum precipitation in a two-dimensional fracture network in a 0.1 m by 0.1 m domain. The out-of-plane fracture thickness is 1 m. The inlet and outlet heads are 0.2 m and 0 m. The inlet calcium and sulfate concentrations are each 20 mmol/kgw. The reaction uses surface-weighted chemical age and full-aperture volume conservation.

## Inputs

| File | Meaning |
| --- | --- |
| `parameters.json` | Reaction duration, particle count, transport and geometry update intervals, and tracer settings |
| `input/geometry.txt` | Initial fracture segments as `x1 y1 x2 y2 b0` in metres, following the `file` header and segment count |
| `input/segment_index.csv` | Fixed segment IDs, endpoints, initial full aperture and length |
| `input/observer_index.txt` | Segment mapping used by the solver |
| `chemistry/response.json` | Fitted gypsum reaction coefficients and their reference water volume and aperture |

The baseline duration is 6,000,000 s, the number of reaction particles is 1,000,000, the transport batch is 100 s, and the geometry update interval is 500 s. Passive tracer tests use the geometries at reaction fractions 0 and 1.

All commands are run from the repository root. To adjust numerical settings, copy `parameters.json` and pass the copy to `python3 run.py run --config <path> --output <new-directory>`. The transport batch must divide the geometry interval. The reaction duration must be a multiple of ten geometry intervals. Keep the three geometry files consistent and recalibrate the chemical reference if defining a new physical geometry.
