# Field-API benchmark report

Generated on 2026-12-03 by `tools/ectrans_field_api_benchmark.py report`, from `benchmark-results`.

Compilers: **nvidia**, **intel**.  
Workloads (truncation, fields × levels): T79 5×5, T79 10×10, T79 20×20, T79 40×40, T159 40×40, T159 80×80.

## How to read the tables

Each case runs the executable twice with `--uvders --scders --vordiv` and compares:

- **field-api**: `--field-api`
- **reference**: `--keep-pgp-arrays-on-device --keep-psp-arrays-on-device` on GPU, no extra flag on CPU

**Δ = (field-api − reference) / reference.** A negative Δ means field-api is faster, a positive Δ means it is slower: ${\color{red}\text{red}}$ = field-api slower, ${\color{green}\text{green}}$ = field-api faster. Values of ±10 % or more are in **bold**.

- *Time step*: mean of the last 7 time steps
- *INV* / *DIR*: mean time of `INV_TRANS` / `DIR_TRANS` from the timing statistics

## Summary

Δ of the time step, averaged over all workloads, with the range over workloads in brackets.

| Executable | nvidia<br>callmode 1 | nvidia<br>callmode 2 | intel<br>callmode 1 | intel<br>callmode 2 |
|---|:---:|:---:|:---:|:---:|
| `ectrans-benchmark-gpu-dp` | ${\color{red}+5.2\,\%}$ [+3 … +7] | ${\color{green}-2.2\,\%}$ [-8 … +5] | – | – |
| `ectrans-benchmark-gpu-sp` | ${\color{red}+9.0\,\%}$ [+4 … +17] | ${\color{green}-5.7\,\%}$ [-11 … -0] | – | – |
| `ectrans-benchmark-cpu-dp` | ${\color{red}\mathbf{+21.7\,\%}}$ [+12 … +44] | ${\color{red}\mathbf{+18.8\,\%}}$ [+11 … +39] | ${\color{red}+0.6\,\%}$ [-2 … +2] | ${\color{green}-1.9\,\%}$ [-4 … -0] |
| `ectrans-benchmark-cpu-sp` | ${\color{red}\mathbf{+37.3\,\%}}$ [+16 … +65] | ${\color{red}\mathbf{+30.5\,\%}}$ [+13 … +53] | ${\color{green}-3.6\,\%}$ [-8 … +0] | ${\color{green}-4.3\,\%}$ [-8 … -0] |

## Results per executable

### 1. `ectrans-benchmark-gpu-dp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 5.57 | ${\color{red}+4.1\,\%}$ | ${\color{red}+2.8\,\%}$ | ${\color{red}+5.2\,\%}$ | 5.81 | ${\color{green}-2.5\,\%}$ | ${\color{green}-2.4\,\%}$ | ${\color{green}-3.8\,\%}$ |
| T79 10×10 | 5.81 | ${\color{red}+3.2\,\%}$ | ${\color{red}+2.4\,\%}$ | ${\color{red}+4.0\,\%}$ | 6.43 | ${\color{green}-6.4\,\%}$ | ${\color{green}-6.0\,\%}$ | ${\color{green}-6.5\,\%}$ |
| T79 20×20 | 9.03 | ${\color{red}+6.5\,\%}$ | ${\color{red}+5.5\,\%}$ | ${\color{red}+8.5\,\%}$ | 10.46 | ${\color{green}-7.9\,\%}$ | ${\color{green}-5.5\,\%}$ | ${\color{green}\mathbf{-11.5\,\%}}$ |
| T79 40×40 | 20.61 | ${\color{red}+6.9\,\%}$ | ${\color{red}+6.2\,\%}$ | ${\color{red}\mathbf{+13.2\,\%}}$ | 23.01 | ${\color{red}+4.8\,\%}$ | ${\color{red}+5.1\,\%}$ | ${\color{green}-2.3\,\%}$ |
| T159 40×40 | 73.94 | ${\color{red}+5.3\,\%}$ | ${\color{red}+4.1\,\%}$ | ${\color{red}+8.4\,\%}$ | 77.27 | ${\color{red}+0.8\,\%}$ | ${\color{red}+1.6\,\%}$ | ${\color{red}+0.5\,\%}$ |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-gpu-dp callmode 1](benchmark-plots/nvidia/ectrans-benchmark-gpu-dp__callmode-1.png) | ![nvidia ectrans-benchmark-gpu-dp callmode 2](benchmark-plots/nvidia/ectrans-benchmark-gpu-dp__callmode-2.png) |

---

### 2. `ectrans-benchmark-gpu-sp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 2.70 | ${\color{red}+3.7\,\%}$ | ${\color{red}+2.3\,\%}$ | ${\color{red}+4.8\,\%}$ | 3.00 | ${\color{green}-6.7\,\%}$ | ${\color{green}-7.1\,\%}$ | ${\color{green}-6.8\,\%}$ |
| T79 10×10 | 3.20 | ${\color{red}+6.2\,\%}$ | ${\color{red}+5.6\,\%}$ | ${\color{red}+7.9\,\%}$ | 3.81 | ${\color{green}\mathbf{-10.9\,\%}}$ | ${\color{green}-9.4\,\%}$ | ${\color{green}\mathbf{-12.7\,\%}}$ |
| T79 20×20 | 5.70 | ${\color{red}+9.8\,\%}$ | ${\color{red}+8.3\,\%}$ | ${\color{red}\mathbf{+13.5\,\%}}$ | 7.00 | ${\color{green}\mathbf{-10.2\,\%}}$ | ${\color{green}-6.4\,\%}$ | ${\color{green}\mathbf{-16.5\,\%}}$ |
| T79 40×40 | 15.10 | ${\color{red}\mathbf{+16.9\,\%}}$ | ${\color{red}\mathbf{+14.3\,\%}}$ | ${\color{red}\mathbf{+24.0\,\%}}$ | 17.67 | ${\color{green}-0.1\,\%}$ | ${\color{red}+2.5\,\%}$ | ${\color{green}-7.2\,\%}$ |
| T159 40×40 | 47.59 | ${\color{red}+8.2\,\%}$ | ${\color{red}+3.2\,\%}$ | ${\color{red}+8.8\,\%}$ | 51.43 | ${\color{green}-0.8\,\%}$ | ${\color{red}+0.1\,\%}$ | ${\color{green}-3.0\,\%}$ |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-gpu-sp callmode 1](benchmark-plots/nvidia/ectrans-benchmark-gpu-sp__callmode-1.png) | ![nvidia ectrans-benchmark-gpu-sp callmode 2](benchmark-plots/nvidia/ectrans-benchmark-gpu-sp__callmode-2.png) |

---

### 3. `ectrans-benchmark-cpu-dp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 36.99 | ${\color{red}\mathbf{+43.5\,\%}}$ | ${\color{red}\mathbf{+41.8\,\%}}$ | ${\color{red}\mathbf{+48.9\,\%}}$ | 38.19 | ${\color{red}\mathbf{+39.1\,\%}}$ | ${\color{red}\mathbf{+37.6\,\%}}$ | ${\color{red}\mathbf{+44.2\,\%}}$ |
| T79 10×10 | 168.14 | ${\color{red}\mathbf{+11.8\,\%}}$ | ${\color{red}+4.2\,\%}$ | ${\color{red}\mathbf{+44.4\,\%}}$ | 169.41 | ${\color{red}\mathbf{+11.0\,\%}}$ | ${\color{red}+3.4\,\%}$ | ${\color{red}\mathbf{+45.9\,\%}}$ |
| T79 20×20 | 674.14 | ${\color{red}\mathbf{+14.4\,\%}}$ | ${\color{red}\mathbf{+12.8\,\%}}$ | ${\color{red}\mathbf{+19.1\,\%}}$ | 689.83 | ${\color{red}\mathbf{+11.3\,\%}}$ | ${\color{red}+9.7\,\%}$ | ${\color{red}\mathbf{+16.3\,\%}}$ |
| T79 40×40 | 2805.74 | ${\color{red}\mathbf{+16.9\,\%}}$ | ${\color{red}\mathbf{+14.0\,\%}}$ | ${\color{red}\mathbf{+26.1\,\%}}$ | 2873.74 | ${\color{red}\mathbf{+13.9\,\%}}$ | ${\color{red}\mathbf{+11.2\,\%}}$ | ${\color{red}\mathbf{+22.7\,\%}}$ |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-cpu-dp callmode 1](benchmark-plots/nvidia/ectrans-benchmark-cpu-dp__callmode-1.png) | ![nvidia ectrans-benchmark-cpu-dp callmode 2](benchmark-plots/nvidia/ectrans-benchmark-cpu-dp__callmode-2.png) |

#### intel

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 47.97 | ${\color{red}+0.8\,\%}$ | ${\color{red}+0.7\,\%}$ | ${\color{red}+0.7\,\%}$ | 48.60 | ${\color{green}-0.1\,\%}$ | ${\color{red}+0.7\,\%}$ | ${\color{red}+2.5\,\%}$ |
| T79 10×10 | 226.27 | ${\color{green}-1.5\,\%}$ | ${\color{green}-3.4\,\%}$ | ${\color{red}+2.4\,\%}$ | 233.13 | ${\color{green}-4.1\,\%}$ | ${\color{green}-4.9\,\%}$ | ${\color{green}-0.1\,\%}$ |
| T79 20×20 | 853.59 | ${\color{red}+1.8\,\%}$ | ${\color{red}+1.1\,\%}$ | ${\color{red}+4.4\,\%}$ | 863.27 | ${\color{green}-0.8\,\%}$ | ${\color{green}-1.2\,\%}$ | ${\color{red}+0.2\,\%}$ |
| T79 40×40 | 3829.06 | ${\color{red}+1.2\,\%}$ | ${\color{green}-0.5\,\%}$ | ${\color{red}+1.3\,\%}$ | 3915.26 | ${\color{green}-2.6\,\%}$ | ${\color{green}-2.7\,\%}$ | ${\color{green}-2.7\,\%}$ |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![intel ectrans-benchmark-cpu-dp callmode 1](benchmark-plots/intel/ectrans-benchmark-cpu-dp__callmode-1.png) | ![intel ectrans-benchmark-cpu-dp callmode 2](benchmark-plots/intel/ectrans-benchmark-cpu-dp__callmode-2.png) |

---

### 4. `ectrans-benchmark-cpu-sp`

#### nvidia

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 31.46 | ${\color{red}\mathbf{+51.1\,\%}}$ | ${\color{red}\mathbf{+47.4\,\%}}$ | ${\color{red}\mathbf{+63.0\,\%}}$ | 32.71 | ${\color{red}\mathbf{+45.5\,\%}}$ | ${\color{red}\mathbf{+42.6\,\%}}$ | ${\color{red}\mathbf{+52.9\,\%}}$ |
| T79 10×10 | 134.14 | ${\color{red}\mathbf{+26.9\,\%}}$ | ${\color{red}\mathbf{+17.9\,\%}}$ | ${\color{red}\mathbf{+80.4\,\%}}$ | 142.87 | ${\color{red}\mathbf{+14.9\,\%}}$ | ${\color{red}+5.5\,\%}$ | ${\color{red}\mathbf{+55.5\,\%}}$ |
| T79 20×20 | 490.01 | ${\color{red}\mathbf{+16.2\,\%}}$ | ${\color{red}\mathbf{+10.6\,\%}}$ | ${\color{red}\mathbf{+32.1\,\%}}$ | 503.47 | ${\color{red}\mathbf{+13.0\,\%}}$ | ${\color{red}+7.1\,\%}$ | ${\color{red}\mathbf{+30.9\,\%}}$ |
| T79 40×40 | 2009.94 | ${\color{red}\mathbf{+27.4\,\%}}$ | ${\color{red}\mathbf{+26.7\,\%}}$ | ${\color{red}\mathbf{+29.9\,\%}}$ | 2026.83 | ${\color{red}\mathbf{+26.2\,\%}}$ | ${\color{red}\mathbf{+25.9\,\%}}$ | ${\color{red}\mathbf{+27.2\,\%}}$ |
| T159 40×40 | 11111.71 | ${\color{red}\mathbf{+64.8\,\%}}$ | ${\color{red}\mathbf{+75.3\,\%}}$ | ${\color{red}\mathbf{+22.5\,\%}}$ | 11982.97 | ${\color{red}\mathbf{+53.0\,\%}}$ | ${\color{red}\mathbf{+60.7\,\%}}$ | ${\color{red}\mathbf{+19.9\,\%}}$ |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![nvidia ectrans-benchmark-cpu-sp callmode 1](benchmark-plots/nvidia/ectrans-benchmark-cpu-sp__callmode-1.png) | ![nvidia ectrans-benchmark-cpu-sp callmode 2](benchmark-plots/nvidia/ectrans-benchmark-cpu-sp__callmode-2.png) |

#### intel

| Workload | callmode 1<br>ref step (ms) | Δ step | Δ INV | Δ DIR | callmode 2<br>ref step (ms) | Δ step | Δ INV | Δ DIR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T79 5×5 | 41.77 | ${\color{red}+0.1\,\%}$ | ${\color{red}+2.0\,\%}$ | ${\color{green}-5.4\,\%}$ | 42.31 | ${\color{green}-1.5\,\%}$ | ${\color{red}+0.4\,\%}$ | ${\color{green}-6.7\,\%}$ |
| T79 10×10 | 174.93 | ${\color{green}-7.8\,\%}$ | ${\color{green}-8.8\,\%}$ | ${\color{green}-3.5\,\%}$ | 175.03 | ${\color{green}-8.1\,\%}$ | ${\color{green}-9.4\,\%}$ | ${\color{green}-4.2\,\%}$ |
| T79 20×20 | 642.26 | ${\color{green}-3.4\,\%}$ | ${\color{green}-1.9\,\%}$ | ${\color{green}-7.1\,\%}$ | 643.49 | ${\color{green}-5.0\,\%}$ | ${\color{green}-3.8\,\%}$ | ${\color{green}-8.4\,\%}$ |
| T79 40×40 | 2611.76 | ${\color{green}-1.3\,\%}$ | ${\color{green}-0.7\,\%}$ | ${\color{green}-2.6\,\%}$ | 2612.19 | ${\color{green}-0.3\,\%}$ | ${\color{green}-0.1\,\%}$ | ${\color{green}-2.2\,\%}$ |
| T159 40×40 | 14125.81 | ${\color{green}-5.6\,\%}$ | ${\color{green}-7.4\,\%}$ | ${\color{green}-2.2\,\%}$ | 14160.83 | ${\color{green}-6.4\,\%}$ | ${\color{green}-7.0\,\%}$ | ${\color{green}-3.4\,\%}$ |

| callmode 1 | callmode 2 |
|:---:|:---:|
| ![intel ectrans-benchmark-cpu-sp callmode 1](benchmark-plots/intel/ectrans-benchmark-cpu-sp__callmode-1.png) | ![intel ectrans-benchmark-cpu-sp callmode 2](benchmark-plots/intel/ectrans-benchmark-cpu-sp__callmode-2.png) |
