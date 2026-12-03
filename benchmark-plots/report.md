# Field-API benchmark report

Generated on 2026-12-03 by `tools/ectrans_field_api_benchmark.py report`, from `../benchmark-results`.

Compilers: **nvidia**.  
Workloads (truncation, fields × levels): T79 5×5, T79 10×10, T79 20×20, T79 40×40, T159 20×20, T159 40×40.

## How to read the tables

Each case runs the executable twice with `--uvders --scders --vordiv` and compares:

- **field-api**: `--field-api`
- **reference**: `--keep-pgp-arrays-on-device --keep-psp-arrays-on-device` on GPU, no extra flag on CPU

**Δ = (field-api − reference) / reference.** A negative Δ means field-api is faster, a positive Δ means it is slower. Values of ±10 % or more are in **bold**.

- *Time step*: mean of the last 7 time steps
- *INV* / *DIR*: mean time of `INV_TRANS` / `DIR_TRANS` from the timing statistics

## Summary

Δ of the time step, averaged over all workloads, with the range over workloads in brackets.

| Executable | nvidia<br>callmode 1 | nvidia<br>callmode 2 |
|---|:---:|:---:|
| `ectrans-benchmark-gpu-dp` | +5.2 % [+3 … +7] | -2.2 % [-8 … +5] |
| `ectrans-benchmark-gpu-sp` | +9.0 % [+4 … +17] | -5.7 % [-11 … -0] |
| `ectrans-benchmark-cpu-dp` | **+21.7 %** [+12 … +44] | **+18.8 %** [+11 … +39] |
| `ectrans-benchmark-cpu-sp` | **+37.3 %** [+16 … +65] | **+30.5 %** [+13 … +53] |

## Results per executable

### `ectrans-benchmark-gpu-dp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 5.57 | +4.1 % | +2.8 % | +5.2 % | 5.81 | -2.5 % | -2.4 % | -3.8 % |
| T79 10×10 | 5.81 | +3.2 % | +2.4 % | +4.0 % | 6.43 | -6.4 % | -6.0 % | -6.5 % |
| T79 20×20 | 9.03 | +6.5 % | +5.5 % | +8.5 % | 10.46 | -7.9 % | -5.5 % | **-11.5 %** |
| T79 40×40 | 20.61 | +6.9 % | +6.2 % | **+13.2 %** | 23.01 | +4.8 % | +5.1 % | -2.3 % |
| T159 40×40 | 73.94 | +5.3 % | +4.1 % | +8.4 % | 77.27 | +0.8 % | +1.6 % | +0.5 % |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-gpu-dp callmode 1](nvidia/ectrans-benchmark-gpu-dp__callmode-1.png) | ![nvidia ectrans-benchmark-gpu-dp callmode 2](nvidia/ectrans-benchmark-gpu-dp__callmode-2.png) |

### `ectrans-benchmark-gpu-sp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 2.70 | +3.7 % | +2.3 % | +4.8 % | 3.00 | -6.7 % | -7.1 % | -6.8 % |
| T79 10×10 | 3.20 | +6.2 % | +5.6 % | +7.9 % | 3.81 | **-10.9 %** | -9.4 % | **-12.7 %** |
| T79 20×20 | 5.70 | +9.8 % | +8.3 % | **+13.5 %** | 7.00 | **-10.2 %** | -6.4 % | **-16.5 %** |
| T79 40×40 | 15.10 | **+16.9 %** | **+14.3 %** | **+24.0 %** | 17.67 | -0.1 % | +2.5 % | -7.2 % |
| T159 40×40 | 47.59 | +8.2 % | +3.2 % | +8.8 % | 51.43 | -0.8 % | +0.1 % | -3.0 % |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-gpu-sp callmode 1](nvidia/ectrans-benchmark-gpu-sp__callmode-1.png) | ![nvidia ectrans-benchmark-gpu-sp callmode 2](nvidia/ectrans-benchmark-gpu-sp__callmode-2.png) |

### `ectrans-benchmark-cpu-dp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 36.99 | **+43.5 %** | **+41.8 %** | **+48.9 %** | 38.19 | **+39.1 %** | **+37.6 %** | **+44.2 %** |
| T79 10×10 | 168.14 | **+11.8 %** | +4.2 % | **+44.4 %** | 169.41 | **+11.0 %** | +3.4 % | **+45.9 %** |
| T79 20×20 | 674.14 | **+14.4 %** | **+12.8 %** | **+19.1 %** | 689.83 | **+11.3 %** | +9.7 % | **+16.3 %** |
| T79 40×40 | 2805.74 | **+16.9 %** | **+14.0 %** | **+26.1 %** | 2873.74 | **+13.9 %** | **+11.2 %** | **+22.7 %** |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-cpu-dp callmode 1](nvidia/ectrans-benchmark-cpu-dp__callmode-1.png) | ![nvidia ectrans-benchmark-cpu-dp callmode 2](nvidia/ectrans-benchmark-cpu-dp__callmode-2.png) |

### `ectrans-benchmark-cpu-sp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 31.46 | **+51.1 %** | **+47.4 %** | **+63.0 %** | 32.71 | **+45.5 %** | **+42.6 %** | **+52.9 %** |
| T79 10×10 | 134.14 | **+26.9 %** | **+17.9 %** | **+80.4 %** | 142.87 | **+14.9 %** | +5.5 % | **+55.5 %** |
| T79 20×20 | 490.01 | **+16.2 %** | **+10.6 %** | **+32.1 %** | 503.47 | **+13.0 %** | +7.1 % | **+30.9 %** |
| T79 40×40 | 2009.94 | **+27.4 %** | **+26.7 %** | **+29.9 %** | 2026.83 | **+26.2 %** | **+25.9 %** | **+27.2 %** |
| T159 40×40 | 11111.71 | **+64.8 %** | **+75.3 %** | **+22.5 %** | 11982.97 | **+53.0 %** | **+60.7 %** | **+19.9 %** |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-cpu-sp callmode 1](nvidia/ectrans-benchmark-cpu-sp__callmode-1.png) | ![nvidia ectrans-benchmark-cpu-sp callmode 2](nvidia/ectrans-benchmark-cpu-sp__callmode-2.png) |

## Failed or missing runs

| Compiler | Executable | Workload | Runs | Problem |
|---|---|---|---|---|
| nvidia | `ectrans-benchmark-cpu-dp` | T159 40×40 | callmode 1 (both variants), callmode 2 (both variants) | no output (the run failed or was killed) |
| nvidia | `ectrans-benchmark-gpu-dp` | T159 20×20 | callmode 1 (both variants), callmode 2 (both variants) | no result file |
| nvidia | `ectrans-benchmark-gpu-sp` | T159 20×20 | callmode 1 (both variants), callmode 2 (both variants) | no result file |
| nvidia | `ectrans-benchmark-cpu-dp` | T159 20×20 | callmode 1 (both variants), callmode 2 (both variants) | no result file |
| nvidia | `ectrans-benchmark-cpu-sp` | T159 20×20 | callmode 1 (both variants), callmode 2 (both variants) | no result file |
