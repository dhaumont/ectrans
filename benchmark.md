# GOAL

Write a python script that will benchmark the four software versions of ectrans-benchmark-gpu-dp, ectrans-benchmark-gpu-sp, ectrans-benchmark-cpu-dp and ectrans-benchmark-cpu-sp, to measure the influence of --field-api

- ectrans-benchmark-gpu-dp: version on GPU, double-precision
- ectrans-benchmark-gpu-sp: version on GPU, single-precision
- ectrans-benchmark-cpu-dp: version on CPU, double-precision
- ectrans-benchmark-cpu-sp: version on CPU, single-precision

The source code of the benchmark is src/programs/ectrans-benchmark.F90.

The script will have three different mode:

- a `profile` mode that will generate the output files
- a `placeholder` mode that will generate fake output files
- a `plot` mode that will generate the plots from the output files


Before starting any actual measurement, we will execute the script in placeholder mode, that will generate fake output files, that we will use to create the plots and iterate on the design of the plots.

For each executables, we will perform a scaling test where we will vary the different parameters and compare the version with and without field api.

For each parameter and each executable, the script will output a graph on disk with matplolib, comparing the two versions.
The horizontal axis of the plot will be the workload.
The vertical axis the times that are specified below in the section `Extracting measurements from the output files
(aveage of the timing for the last time steps, average timings of INV_TRANS and DIR_TRANS). 
Normalize the values such that they can be displayed together nicely on the graph

To vary the workload, you can change the parameters `-f 40` and `-l 40` as well as the truncation `-t` from the command line.

We want to create a different graph for each of these combinations:

1) --nproma NPROMA with NPROMA in [1,32,64]
2) --callmode mode with mode in [1,2]
For each combination, create a different plot for each executable, and put the two lines `with field api` and `reference` (the version without field api)


## How to run an executable

Examples of commands to run the different version of the software

- with field-api: 
```
build-nvidia/bin/ectrans-benchmark-gpu-dp -f 40 -l 40  --uvders --scders --vordiv  --field-api
build-nvidia/bin/ectrans-benchmark-gpu-sp -f 40 -l 40  --uvders --scders --vordiv  --field-api
build-nvidia/bin/ectrans-benchmark-cpu-dp -f 40 -l 40  --uvders --scders --vordiv  --field-api
build-nvidia/bin/ectrans-benchmark-cpu-sp -f 40 -l 40  --uvders --scders --vordiv  --field-api
```

- without field-api: 
```
build-nvidia/bin/ectrans-benchmark-gpu-dp -f 40 -l 40  --uvders --scders --vordiv --keep-pgp-arrays-on-device --keep-psp-arrays-on-device 
build-nvidia/bin/ectrans-benchmark-gpu-sp -f 40 -l 40  --uvders --scders --vordiv --keep-pgp-arrays-on-device --keep-psp-arrays-on-device 
build-nvidia/bin/ectrans-benchmark-cpu-dp -f 40 -l 40  --uvders --scders --vordiv --keep-pgp-arrays-on-device --keep-psp-arrays-on-device 
build-nvidia/bin/ectrans-benchmark-cpu-sp -f 40 -l 40  --uvders --scders --vordiv --keep-pgp-arrays-on-device --keep-psp-arrays-on-device 
```

## output example
```
cTrans at version: 2.2.0
commit: e645ddef0f2221b7777d5543596a9595fbbf113d

 SETUP_TRANS: LDUSEFFTW option is not relevant for GPUs
 R%NTMAX=           79
 R%NSMAX=           79
 setup_trans: sizes1 NUMP=           80
 Using OpenACC
    FG%ZAS:      1071104B
    FG%ZAA:      1071104B
   FG%ZAS0:        26240B
   FG%ZAA0:        25600B
 FG%ZEPSNM:        52480B
 ===GPU arrays successfully allocated
 
======= Start of runtime parameters =======
 
call_mode  2
nsmax      79
grid       O80
ndgl       160
nproc      1
nthread    4
nprgpns    1
nprgpew    1
nprtrw     1
nprtrv     1
ngptot     28480
ngptotg    28480
nfld       40
nlev       40
nproma     28480
npromatr   0
ngpblks    1
nspec2     6480
nspec2g    6480
luseflt    F
lusefftw   F
nopt_mem_tr0
lvordiv    T
lscders    T
luvder     T
lfield_api T
lalloperm  T
lpgp_on_gpu F
lpsp_on_gpu F
 
======= End of runtime parameters =======
 
 
ectrans_benchmark initialisation, on 1 tasks, took      0.35 sec
 
Running for 10 iterations with 3 extra warm-up iterations
 
 DEV_ALLOC_SIZE = 68719476736
Time step      1 took  6.6435
Time step      2 took  0.0255
Time step      3 took  0.0245
Time step      4 took  0.0245
Time step      5 took  0.0243
Time step      6 took  0.0239
Time step      7 took  0.0239
Time step      8 took  0.0239
Time step      9 took  0.0239
Time step     10 took  0.0238
Time step     11 took  0.0238
Time step     12 took  0.0239
Time step     13 took  0.0238
 
======= End of spectral transforms  =======
 
======= Start of time step stats =======
 
Inverse transforms
------------------
avg  (s):   0.0166
min  (s):   0.0165
max  (s):   0.0170
med  (s):   0.0165
 
Direct transforms
-----------------
avg  (s):   0.0074
min  (s):   0.0074
max  (s):   0.0075
med  (s):   0.0074
 
Inverse-direct transforms
-------------------------
avg  (s):   0.0240
min  (s):   0.0238
max  (s):   0.0245
med  (s):   0.0239
loop (s):   0.2399
 
======= End of time step stats =======
 
===-=== START OF TIMING STATISTICS ===-===
 
STATS FOR ALL TASKS
 NUM ROUTINE                                     CALLS      MEAN(ms)       MAX(ms)   FRAC(%)  UNBAL(%)
   0 PROGRAM        - Total                          1      7978.648      7978.648    100.00      0.00
   1 SETUP_TRANS0   - Setup ecTrans                  1         0.100         0.100      0.00      0.00
   2 SETUP_TRANS    - Setup ecTrans handle           1        31.400        31.400      0.39      0.00
   3 TIME STEP      - Time step                     10        23.987        23.987      3.01      0.00
   4 INV_TRANS      - Inverse transform             10        16.588        16.588      2.08      0.00
   5 DIR_TRANS      - Direct transform              10         7.387         7.387      0.93      0.00
 102 LTINV_CTL      - Inv. Legendre transform       10         2.645         2.645      0.33      0.00
 103 LTDIR_CTL      - Dir. Legendre transform       10         2.599         2.599      0.33      0.00
 106 FTDIR_CTL      - Dir. Fourier transform        10         2.014         2.014      0.25      0.00
 107 FTINV_CTL      - Inv. Fourier transform        10         6.815         6.815      0.85      0.00
 140 SULEG          - Comp. of Leg. poly.            1         7.387         7.387      0.09      0.00
 152 LTINV_CTL      - M to L transposition          10         3.400         3.400      0.43      0.00
 153 LTDIR_CTL      - L to M transposition          10         1.136         1.136      0.14      0.00
 157 FTINV_CTL      - L to G transposition          10         2.703         2.703      0.34      0.00
 158 FTDIR_CTL      - G to L transposition          10         1.013         1.013      0.13      0.00
 400 GSTATS         - GSTATS itself               1139         0.000         0.000      0.00      0.00
 411 TRGTOL/TRLTOM  - MPI communications            10         0.008         0.008      0.00      0.00
 412 LTDIR/TRGTOL   - H<->D copies (direct)         10         0.031         0.031      0.00      0.00
 413 FTDIR          - Low level FFT                 10         1.978         1.978      0.25      0.00
 414 LEDIR          - Mat. mul.                     20         0.949         0.949      0.24      0.00
 421 TRLTOG/TRMTOL  - MPI communications            10         0.000         0.000      0.00      0.00
 422 LTINV/TRLTOG   - H<->D copies (inverse)        20         0.006         0.006      0.00      0.00
 423 FTINV          - Low level FFT                 10         5.514         5.514      0.69      0.00
 424 LEINV          - Mat. mul.                     20         1.175         1.175      0.29      0.00
TOTAL MEASURED IMBALANCE =       0.0 SECONDS,  0.0 PERCENT
TOTAL WALLCLOCK TIME       7.979 CPU TIME      7.979 VECTOR TIME       7.979
```

## Extracting measurements from the output files

From this output files, we want to compute the following quantities:
1)_ `the aveage of the timing for the last time steps` (when the measurement is stable)
```
Time step      7 took  0.0239
Time step      8 took  0.0239
Time step      9 took  0.0239
Time step     10 took  0.0238
Time step     11 took  0.0238
Time step     12 took  0.0239
Time step     13 took  0.0238
```

2) `the average timings of INV_TRANS and DIR_TRANS`

In this example, the timings are 16.588 and 7.387

```
  4 INV_TRANS      - Inverse transform             10        16.588        16.588      2.08      0.00
  5 DIR_TRANS      - Direct transform              10         7.387         7.387      0.93      0.00 
```

