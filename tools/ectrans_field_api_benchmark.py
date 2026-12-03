#!/usr/bin/env python3
# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Field-API scaling study for the ecTrans benchmark executables.

Compares ectrans-benchmark-{gpu,cpu}-{dp,sp} run with --field-api against a
reference run (--keep-pgp-arrays-on-device --keep-psp-arrays-on-device) while
the workload (-t, -f, -l) grows, for each value of --nproma and --callmode.

Modes:
  profile      run the executables and store their output
  placeholder  write fake output files with the same structure
  plot         parse the output files, write summary.csv and one plot per
               (executable, parameter value)
  compare      plot the nvidia and intel results together
  report       regenerate all plots and write report.md with tables of the
               field-api vs reference change for every compiler and case

--compiler nvidia|intel (default nvidia) selects the subfolder
benchmark-results/<compiler> and benchmark-plots/<compiler>, and the default
executables folder build-<compiler>/bin.

Typical use:
  tools/ectrans_field_api_benchmark.py placeholder
  tools/ectrans_field_api_benchmark.py plot
  tools/ectrans_field_api_benchmark.py profile --compiler intel --bin-dir ../../build-intel/bin
  tools/ectrans_field_api_benchmark.py plot --compiler intel
  tools/ectrans_field_api_benchmark.py compare
"""

import argparse
import csv
import os
import random
import re
import shlex
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

EXES = [
    "ectrans-benchmark-gpu-dp",
    "ectrans-benchmark-gpu-sp",
    "ectrans-benchmark-cpu-dp",
    "ectrans-benchmark-cpu-sp",
]

# --field-api and --keep-*-arrays-on-device are the two variants compared.
# The CPU executables have no device, so their reference run gets no extra flag.
VARIANTS = {
    "field-api": ["--field-api"],
    "reference": ["--keep-pgp-arrays-on-device", "--keep-psp-arrays-on-device"],
}


def is_gpu(exe):
    return "-gpu-" in Path(exe).name


def variant_args(exe, variant):
    if variant == "reference" and not is_gpu(exe):
        return []
    return VARIANTS[variant]

COMMON_ARGS = ["--uvders", "--scders", "--vordiv"]

# Each value gives one plot per executable; the other parameter keeps its default.
FAMILIES = {    
    "callmode": [1, 2]
}

# Workload points (truncation, nfld, nlev).
WORKLOADS = [
    (79, 5, 5),
    (79, 10, 10),
    (79, 20, 20),
    (79, 40, 40),
    (159, 20, 20),
    (159, 40, 40),
]

COMPILERS = ["nvidia", "intel"]

# Results and plots of each compiler go in a subfolder named after it.
RESULTS_DIR = REPO_ROOT / "benchmark-results"
PLOTS_DIR = REPO_ROOT / "benchmark-plots"

PLACEHOLDER_MARKER = "# PLACEHOLDER output written by ectrans_field_api_benchmark.py, not a real run"
COMMAND_PREFIX = "# command: "

METRICS = [
    ("timestep_ms", "Time step (avg of last steps)", "tab:blue"),
    ("inv_trans_ms", "INV_TRANS (mean)", "tab:red"),
    ("dir_trans_ms", "DIR_TRANS (mean)", "tab:green"),
]
VARIANT_STYLE = {
    "field-api": dict(linestyle="-", marker="o"),
    "reference": dict(linestyle="--", marker="s"),
}


# --------------------------------------------------------------------------- helpers

def ngptot_octahedral(t):
    """Number of grid points of the cubic octahedral grid O(t+1)."""
    n = t + 1
    return 4 * n * (n + 1) + 32 * n


def workload_size(t, f, l):
    return ngptot_octahedral(t) * f * l


def family_option(family):
    return {"nproma": "--nproma", "callmode": "--callmode"}[family]


def run_path(results_dir, exe, family, value, workload, variant):
    t, f, l = workload
    return Path(results_dir) / exe / f"{family}-{value}__t{t}_f{f}_l{l}__{variant}.txt"


def command(binary, family, value, workload, variant, niter=None, niter_warmup=None):
    t, f, l = workload
    cmd = [str(binary), "-t", str(t), "-f", str(f), "-l", str(l),
           family_option(family), str(value)]
    cmd += COMMON_ARGS + variant_args(binary, variant)
    if niter is not None:
        cmd += ["-n", str(niter)]
    if niter_warmup is not None:
        cmd += ["--niter-warmup", str(niter_warmup)]
    return cmd


def iter_matrix(exes, families, workloads):
    for exe in exes:
        for family in families:
            for value in FAMILIES[family]:
                for workload in workloads:
                    for variant in VARIANTS:
                        yield exe, family, value, workload, variant


def is_placeholder(path):
    with open(path) as fh:
        return "placeholder" in fh.readline().lower()


# --------------------------------------------------------------------------- parsing

TIMESTEP_RE = re.compile(r"^\s*Time step\s+\d+\s+took\s+([0-9.Ee+-]+)", re.M)
ROUTINE_RE = re.compile(
    r"^\s*\d+\s+(INV_TRANS|DIR_TRANS)\s+-.*?\s(\d+)\s+([0-9.]+)\s+([0-9.]+)\s+[0-9.]+\s+[0-9.]+\s*$",
    re.M)
PARAM_KEYS = ["call_mode", "nsmax", "ngptot", "nfld", "nlev", "nproma", "lfield_api",
              "lpgp_on_gpu", "lpsp_on_gpu"]


def parse_output(text, last_steps=7):
    """Extract timings (all in ms) and runtime parameters from a benchmark output."""
    steps = [float(x) for x in TIMESTEP_RE.findall(text)]
    if not steps:
        raise ValueError("no 'Time step N took' lines")
    stable = steps[-last_steps:] if last_steps > 0 else steps
    res = {"timestep_ms": 1000.0 * sum(stable) / len(stable), "nsteps": len(steps)}
    for name, _calls, mean, _max in ROUTINE_RE.findall(text):
        res[name.lower() + "_ms"] = float(mean)
    for key in ("inv_trans_ms", "dir_trans_ms"):
        if key not in res:
            raise ValueError(f"no {key[:-3].upper()} line in timing table")
    for key in PARAM_KEYS:
        m = re.search(rf"^{key}\s+(\S+)\s*$", text, re.M)
        if m:
            v = m.group(1)
            res[key] = {"T": True, "F": False}.get(v, int(v) if v.isdigit() else v)
    return res


def check_params(parsed, family, value, workload, variant):
    """Return a list of mismatches between the file name and the printed parameters."""
    t, f, l = workload
    expected = {"nsmax": t, "nfld": f, "nlev": l,
                "lfield_api": variant == "field-api"}
    expected["call_mode" if family == "callmode" else "nproma"] = value
    return [f"{k}={parsed[k]!r} (expected {v!r})"
            for k, v in expected.items() if k in parsed and parsed[k] != v]


# --------------------------------------------------------------------------- profile

def find_bin_dir(bin_dir, compiler):
    if bin_dir:
        return Path(bin_dir)
    for root in [Path.cwd(), REPO_ROOT, *REPO_ROOT.parents]:
        cand = root / f"build-{compiler}" / "bin"
        if cand.is_dir():
            return cand
    return Path(f"build-{compiler}/bin")


def mode_profile(args):
    bin_dir = find_bin_dir(args.bin_dir, args.compiler)
    print(f"executables from: {bin_dir}")
    n_run = n_skip = n_fail = 0
    missing = set()
    for exe, family, value, workload, variant in iter_matrix(args.exes, args.families, args.workloads):
        binary = bin_dir / exe
        try:
            found = binary.is_file() and os.access(binary, os.X_OK)
        except OSError:
            found = False
        if not found and not args.dry_run:
            if exe not in missing:
                print(f"warning: {binary} not found, skipping its runs", file=sys.stderr)
                missing.add(exe)
            continue
        out = run_path(args.results_dir, exe, family, value, workload, variant)
        cmd = command(binary, family, value, workload, variant, args.niter, args.niter_warmup)
        cmdline = shlex.join(cmd)
        if out.exists() and not args.force and not is_placeholder(out):
            print(f"skip (exists): {out}")
            n_skip += 1
            continue
        print(f"run: {cmdline}")
        if args.dry_run:
            continue
        out.parent.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        out.write_text(f"{COMMAND_PREFIX}{cmdline}\n{proc.stdout}")
        n_run += 1
        if proc.returncode != 0:
            n_fail += 1
            print(f"warning: exit code {proc.returncode}, see {out}", file=sys.stderr)
    print(f"profile: {n_run} run, {n_skip} skipped, {n_fail} failed")
    return 1 if n_fail else 0


# --------------------------------------------------------------------------- placeholder

EXE_FACTOR = {"gpu-dp": 1.0, "gpu-sp": 0.6, "cpu-dp": 8.0, "cpu-sp": 5.0}
FAMILY_FACTOR = {("nproma", 1): 1.6, ("nproma", 32): 1.1, ("nproma", 64): 1.0,
                 ("callmode", 1): 1.05, ("callmode", 2): 1.0}
# Synthetic cost in seconds per (grid point x field x level) on gpu-dp.
BASE_RATE = 2.9e-10
GSTATS_ROWS = [  # num, routine, description, calls, share of the time step
    (102, "LTINV_CTL", "Inv. Legendre transform", 10, 0.110),
    (103, "LTDIR_CTL", "Dir. Legendre transform", 10, 0.108),
    (106, "FTDIR_CTL", "Dir. Fourier transform", 10, 0.084),
    (107, "FTINV_CTL", "Inv. Fourier transform", 10, 0.284),
    (152, "LTINV_CTL", "M to L transposition", 10, 0.142),
    (153, "LTDIR_CTL", "L to M transposition", 10, 0.047),
    (157, "FTINV_CTL", "L to G transposition", 10, 0.113),
    (158, "FTDIR_CTL", "G to L transposition", 10, 0.042),
    (411, "TRGTOL/TRLTOM", "MPI communications", 10, 0.0003),
    (412, "LTDIR/TRGTOL", "H<->D copies (direct)", 10, 0.0013),
    (413, "FTDIR", "Low level FFT", 10, 0.082),
    (414, "LEDIR", "Mat. mul.", 20, 0.040),
    (421, "TRLTOG/TRMTOL", "MPI communications", 10, 0.0),
    (422, "LTINV/TRLTOG", "H<->D copies (inverse)", 20, 0.0003),
    (423, "FTINV", "Low level FFT", 10, 0.230),
    (424, "LEINV", "Mat. mul.", 20, 0.049),
]


def gstats_line(num, routine, desc, calls, mean_ms, total_ms):
    frac = 100.0 * mean_ms * calls / total_ms if total_ms else 0.0
    return f"{num:4d} {routine:<14} - {desc:<28}{calls:6d}  {mean_ms:12.3f}  {mean_ms:12.3f}  {frac:8.2f}  {0.0:8.2f}"


def placeholder_text(exe, family, value, workload, variant, rng, niter=10, nwarm=3):
    t, f, l = workload
    gpu = "-gpu-" in exe
    ngptot = ngptot_octahedral(t)
    nproma = value if family == "nproma" else ngptot
    call_mode = value if family == "callmode" else 2
    nspec2 = (t + 1) * (t + 2)
    is_fa = variant == "field-api"

    step = (BASE_RATE * workload_size(t, f, l) * EXE_FACTOR[exe.split("benchmark-")[1]]
            * FAMILY_FACTOR[(family, value)]
            * (rng.uniform(1.05, 1.25) if is_fa else 1.0) + 2e-4)
    inv_share = rng.uniform(0.66, 0.71)
    steps = [step * rng.uniform(150, 300)] + [step * rng.gauss(1.0, 0.015)
                                               for _ in range(niter + nwarm - 1)]
    timed = steps[nwarm:]
    inv = [s * inv_share for s in timed]
    dirr = [s - i for s, i in zip(timed, inv)]

    def stats(title, vals):
        v = sorted(vals)
        return [title, "-" * len(title),
                f"avg  (s): {sum(v) / len(v):9.4f}", f"min  (s): {v[0]:9.4f}",
                f"max  (s): {v[-1]:9.4f}", f"med  (s): {v[len(v) // 2]:9.4f}"]

    init_s = 0.2 + 1e-9 * ngptot * f * l
    total_ms = 1000.0 * (init_s + sum(steps)) + 31.5
    step_ms = 1000.0 * sum(timed) / niter
    inv_ms = 1000.0 * sum(inv) / niter
    dir_ms = 1000.0 * sum(dirr) / niter
    tf = lambda b: "T" if b else "F"  # noqa: E731

    lines = [
        PLACEHOLDER_MARKER,
        "cTrans at version: 2.2.0",
        "commit: 0000000000000000000000000000000000000000",
        "",
        " SETUP_TRANS: LDUSEFFTW option is not relevant for GPUs" if gpu else "",
        f" R%NTMAX=  {t:11d}",
        f" R%NSMAX=  {t:11d}",
        f" setup_trans: sizes1 NUMP=  {t + 1:11d}",
        " Using OpenACC" if gpu else " Using OpenMP",
        " ",
        "======= Start of runtime parameters =======",
        " ",
        f"call_mode  {call_mode}",
        f"nsmax      {t}",
        f"grid       O{t + 1}",
        f"ndgl       {2 * (t + 1)}",
        "nproc      1", "nthread    4", "nprgpns    1", "nprgpew    1",
        "nprtrw     1", "nprtrv     1",
        f"ngptot     {ngptot}",
        f"ngptotg    {ngptot}",
        f"nfld       {f}",
        f"nlev       {l}",
        f"nproma     {nproma}",
        "npromatr   0",
        f"ngpblks    {-(-ngptot // nproma)}",
        f"nspec2     {nspec2}",
        f"nspec2g    {nspec2}",
        "luseflt    F", "lusefftw   F", "nopt_mem_tr0",
        "lvordiv    T", "lscders    T", "luvder     T",
        f"lfield_api {tf(is_fa)}",
        "lalloperm  T",
        f"lpgp_on_gpu {tf(gpu and not is_fa)}",
        f"lpsp_on_gpu {tf(gpu and not is_fa)}",
        " ",
        "======= End of runtime parameters =======",
        " ", " ",
        f"ectrans_benchmark initialisation, on 1 tasks, took {init_s:9.2f} sec",
        " ",
        f"Running for {niter} iterations with {nwarm} extra warm-up iterations",
        " ",
    ]
    lines += [f"Time step {i:6d} took {s:7.4f}" for i, s in enumerate(steps, 1)]
    lines += [" ", "======= End of spectral transforms  =======", " ",
              "======= Start of time step stats =======", " "]
    lines += stats("Inverse transforms", inv) + [" "]
    lines += stats("Direct transforms", dirr) + [" "]
    lines += stats("Inverse-direct transforms", timed)
    lines += [f"loop (s): {sum(timed):9.4f}", " ",
              "======= End of time step stats =======", " ",
              "===-=== START OF TIMING STATISTICS ===-===", " ",
              "STATS FOR ALL TASKS",
              " NUM ROUTINE                                     CALLS      MEAN(ms)       MAX(ms)   FRAC(%)  UNBAL(%)",
              gstats_line(0, "PROGRAM", "Total", 1, total_ms, total_ms),
              gstats_line(1, "SETUP_TRANS0", "Setup ecTrans", 1, 0.1, total_ms),
              gstats_line(2, "SETUP_TRANS", "Setup ecTrans handle", 1, 31.4, total_ms),
              gstats_line(3, "TIME STEP", "Time step", niter, step_ms, total_ms),
              gstats_line(4, "INV_TRANS", "Inverse transform", niter, inv_ms, total_ms),
              gstats_line(5, "DIR_TRANS", "Direct transform", niter, dir_ms, total_ms)]
    lines += [gstats_line(num, r, d, c, share * step_ms * 10 / c, total_ms)
              for num, r, d, c, share in GSTATS_ROWS]
    lines += ["TOTAL MEASURED IMBALANCE =       0.0 SECONDS,  0.0 PERCENT",
              f"TOTAL WALLCLOCK TIME {total_ms / 1000:12.3f} CPU TIME {total_ms / 1000:12.3f}"
              f" VECTOR TIME {total_ms / 1000:12.3f}"]
    return "\n".join(lines) + "\n"


def mode_placeholder(args):
    rng = random.Random(f"{args.seed}-{args.compiler}")
    n_written = n_kept = 0
    for exe, family, value, workload, variant in iter_matrix(args.exes, args.families, args.workloads):
        out = run_path(args.results_dir, exe, family, value, workload, variant)
        text = placeholder_text(exe, family, value, workload, variant, rng)
        if out.exists() and not is_placeholder(out):
            print(f"keep real result: {out}")
            n_kept += 1
            continue
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text)
        n_written += 1
    print(f"placeholder: {n_written} files written to {args.results_dir}, "
          f"{n_kept} real results kept")
    return 0


# --------------------------------------------------------------------------- plot

def collect(args, results_dir, compiler, failures=None):
    """Parse the result files of one compiler; unparseable files go to `failures`."""
    records = []
    for exe, family, value, workload, variant in iter_matrix(args.exes, args.families, args.workloads):
        path = run_path(results_dir, exe, family, value, workload, variant)
        if not path.exists():
            continue
        text = path.read_text()
        try:
            if not [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]:
                raise ValueError("no output (the run failed or was killed)")
            parsed = parse_output(text, args.last_steps)
        except ValueError as err:
            print(f"warning: cannot parse {path}: {err}", file=sys.stderr)
            if failures is not None:
                failures.append(dict(compiler=compiler, exe=exe, family=family, value=value,
                                     workload=workload, variant=variant, reason=str(err)))
            continue
        for msg in check_params(parsed, family, value, workload, variant):
            print(f"warning: {path}: {msg}", file=sys.stderr)
        t, f, l = workload
        ngptot = parsed.get("ngptot", ngptot_octahedral(t))
        records.append(dict(
            compiler=compiler, exe=exe, family=family, value=value, t=t, f=f, l=l, variant=variant,
            ngptot=ngptot, workload=ngptot * f * l,
            timestep_ms=parsed["timestep_ms"], inv_trans_ms=parsed["inv_trans_ms"],
            dir_trans_ms=parsed["dir_trans_ms"], placeholder=is_placeholder(path),
            file=str(path.relative_to(results_dir))))
    return records


def write_summary(records, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(records[0].keys()))
        w.writeheader()
        w.writerows(records)


def set_workload_ticks(ax, recs):
    """One tick per workload; workloads within 10 % of each other share one label."""
    ticks = []
    for w, t, f, l in sorted({(r["workload"], r["t"], r["f"], r["l"]) for r in recs}):
        if ticks and w < 1.1 * ticks[-1][0]:
            ticks[-1][1].append(f"T{t} {f}×{l}")
        else:
            ticks.append((w, [f"T{t} {f}×{l}"]))
    ax.set_xticks([w for w, _ in ticks])
    ax.set_xticklabels(["\n".join(lbls) for _, lbls in ticks], fontsize=8)


def plot_one(recs, compiler, exe, family, value, out_path, dpi):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    series = {}
    for r in recs:
        series.setdefault(r["variant"], []).append(r)
    for v in series.values():
        v.sort(key=lambda r: r["workload"])

    ref = series.get("reference") or series.get("field-api")
    norm = ref[-1]["timestep_ms"]  # reference time step at the largest workload

    fig, (ax, axr) = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1.2], hspace=0.08))
    for key, label, color in METRICS:
        for variant, rs in series.items():
            ax.plot([r["workload"] for r in rs], [r[key] / norm for r in rs],
                    color=color, label=f"{label} · {variant}", **VARIANT_STYLE[variant])
        if "field-api" in series and "reference" in series:
            fa = {r["workload"]: r[key] for r in series["field-api"]}
            pts = [(r["workload"], fa[r["workload"]] / r[key])
                   for r in series["reference"] if r["workload"] in fa and r[key] > 0]
            if pts:
                axr.plot(*zip(*pts), color=color, marker="o", label=label)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylabel(f"time / reference time step at largest workload\n(= {norm:.3g} ms)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, ncol=2)

    axr.axhline(1.0, color="black", linewidth=0.8)
    axr.set_ylabel("field-api / reference")
    axr.grid(True, alpha=0.3)
    axr.set_xlabel("workload = ngptot × nfld × nlev")

    set_workload_ticks(axr, recs)
    axr.minorticks_off()
    ax.minorticks_off()

    title = f"{compiler}   |   {exe}   |   {family} = {value}"
    if any(r["placeholder"] for r in recs):
        title += "   (PLACEHOLDER DATA)"
    ax.set_title(title)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def group_records(records):
    groups = {}
    for r in records:
        groups.setdefault((r["exe"], r["family"], r["value"]), []).append(r)
    return dict(sorted(groups.items()))


def make_plots(args, compiler, records, plots_dir):
    """One plot per (exe, family, value); returns {key: path}."""
    write_summary(records, plots_dir / "summary.csv")
    paths = {}
    for (exe, family, value), recs in group_records(records).items():
        out = plots_dir / f"{exe}__{family}-{value}.{args.format}"
        plot_one(recs, compiler, exe, family, value, out, args.dpi)
        print(f"wrote {out}")
        paths[(exe, family, value)] = out
    return paths


def mode_plot(args):
    records = collect(args, args.results_dir, args.compiler)
    if not records:
        print(f"no result files found in {args.results_dir}", file=sys.stderr)
        return 1
    paths = make_plots(args, args.compiler, records, args.plots_dir)
    print(f"plot: {len(paths)} plots and summary.csv in {args.plots_dir}")
    return 0


# --------------------------------------------------------------------------- compare

COMPILER_COLOR = {"nvidia": "tab:green", "intel": "tab:blue"}


def plot_compare(recs, exe, family, value, metric, out_path, dpi):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    key, label, _ = next(m for m in METRICS if m[0] == metric)
    series = {}
    for r in recs:
        series.setdefault((r["compiler"], r["variant"]), []).append(r)
    for v in series.values():
        v.sort(key=lambda r: r["workload"])

    fig, (ax, axr) = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1.2], hspace=0.08))
    for compiler in COMPILERS:
        color = COMPILER_COLOR[compiler]
        for variant in VARIANTS:
            rs = series.get((compiler, variant))
            if rs:
                ax.plot([r["workload"] for r in rs], [r[key] for r in rs], color=color,
                        label=f"{compiler} · {variant}", **VARIANT_STYLE[variant])
        fa = {r["workload"]: r[key] for r in series.get((compiler, "field-api"), [])}
        pts = [(r["workload"], fa[r["workload"]] / r[key])
               for r in series.get((compiler, "reference"), []) if r["workload"] in fa and r[key] > 0]
        if pts:
            axr.plot(*zip(*pts), color=color, marker="o", label=compiler)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylabel(f"{label} [ms]")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, ncol=2)

    axr.axhline(1.0, color="black", linewidth=0.8)
    axr.set_ylabel("field-api / reference")
    axr.grid(True, alpha=0.3)
    axr.set_xlabel("workload = ngptot × nfld × nlev")

    set_workload_ticks(axr, recs)
    axr.minorticks_off()
    ax.minorticks_off()

    title = f"{exe}   |   {family} = {value}   |   nvidia vs intel"
    if any(r["placeholder"] for r in recs):
        title += "   (PLACEHOLDER DATA)"
    ax.set_title(title)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def make_compare(args, records, metric):
    """One comparison plot per (exe, family, value); returns {key: path}."""
    plots_dir = args.plots_root / "compare"
    write_summary(records, plots_dir / "summary.csv")
    paths = {}
    for (exe, family, value), recs in group_records(records).items():
        out = plots_dir / f"{exe}__{family}-{value}__{metric}.{args.format}"
        plot_compare(recs, exe, family, value, metric, out, args.dpi)
        print(f"wrote {out}")
        paths[(exe, family, value)] = out
    return paths


def mode_compare(args):
    records = []
    for compiler in COMPILERS:
        recs = collect(args, args.results_root / compiler, compiler)
        if not recs:
            print(f"warning: no {compiler} results in {args.results_root / compiler}", file=sys.stderr)
        records += recs
    if not records:
        return 1
    paths = make_compare(args, records, args.metric)
    print(f"compare: {len(paths)} plots and summary.csv in {args.plots_root / 'compare'}")
    return 0


# --------------------------------------------------------------------------- report

def pct_change(fa, ref):
    return 100.0 * (fa / ref - 1.0)


def fmt_pct(d, threshold):
    if d is None:
        return "–"
    txt = f"{d:+.1f} %"
    return f"**{txt}**" if abs(d) >= threshold else txt


def fmt_workload(workload):
    t, f, l = workload
    return f"T{t} {f}×{l}"


def pair_runs(records):
    """{(compiler, exe, family, value, workload): {variant: record}}"""
    pairs = {}
    for r in records:
        key = (r["compiler"], r["exe"], r["family"], r["value"], (r["t"], r["f"], r["l"]))
        pairs.setdefault(key, {})[r["variant"]] = r
    return pairs


def deltas(pair):
    """Percentage change field-api vs reference per metric, or None if a run is missing."""
    if "field-api" not in pair or "reference" not in pair:
        return None
    return {key: pct_change(pair["field-api"][key], pair["reference"][key])
            for key, _, _ in METRICS if pair["reference"][key] > 0}


def md_table(header, rows, align=None):
    align = align or ["---"] * len(header)
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join(align) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return lines


def md_image(path, base, alt):
    return f"![{alt}]({Path(os.path.relpath(path, base)).as_posix()})"


def mode_report(args):
    import datetime

    out_path = args.output or args.plots_root / "report.md"
    base = out_path.parent
    th = args.threshold

    records, failures, compilers = [], [], []
    for compiler in COMPILERS:
        recs = collect(args, args.results_root / compiler, compiler, failures)
        if recs:
            compilers.append(compiler)
            records += recs
    if not records:
        print(f"no results found in {args.results_root}", file=sys.stderr)
        return 1

    plots = {c: make_plots(args, c, [r for r in records if r["compiler"] == c],
                           args.plots_root / c) for c in compilers}
    compare = make_compare(args, records, "timestep_ms") if len(compilers) > 1 else {}

    pairs = pair_runs(records)
    present = {(r["compiler"], r["exe"], r["family"], r["value"], (r["t"], r["f"], r["l"]), r["variant"])
               for r in records}
    failed = {(f["compiler"], f["exe"], f["family"], f["value"], f["workload"], f["variant"])
              for f in failures}
    missing = [(c, exe, fam, val, wl, var)
               for c in compilers
               for exe, fam, val, wl, var in iter_matrix(args.exes, args.families, args.workloads)
               if (c, exe, fam, val, wl, var) not in present | failed]
    columns = [(fam, val) for fam in args.families for val in FAMILIES[fam]]
    exes = [e for e in args.exes if any(r["exe"] == e for r in records)]
    placeholder = any(r["placeholder"] for r in records)

    L = ["# Field-API benchmark report", ""]
    L += [f"Generated on {datetime.date.today().isoformat()} by "
          f"`tools/ectrans_field_api_benchmark.py report`, from `{os.path.relpath(args.results_root, base)}`.",
          ""]
    if placeholder:
        L += ["> **Warning: some results are placeholder data, not real measurements.**", ""]
    L += ["Compilers: " + ", ".join(f"**{c}**" for c in compilers) + ".  ",
          "Workloads (truncation, fields × levels): "
          + ", ".join(fmt_workload(w) for w in args.workloads) + ".", ""]

    L += ["## How to read the tables", "",
          "Each case runs the executable twice with "
          f"`{' '.join(COMMON_ARGS)}` and compares:", "",
          "- **field-api**: `--field-api`",
          "- **reference**: `--keep-pgp-arrays-on-device --keep-psp-arrays-on-device` on GPU, "
          "no extra flag on CPU", "",
          "**Δ = (field-api − reference) / reference.** A negative Δ means field-api is faster, "
          f"a positive Δ means it is slower. Values of ±{th:g} % or more are in **bold**.", "",
          f"- *Time step*: mean of the last {args.last_steps or 'all'} time steps",
          "- *INV* / *DIR*: mean time of `INV_TRANS` / `DIR_TRANS` from the timing statistics", ""]

    # ---- summary
    L += ["## Summary", "",
          "Δ of the time step, averaged over all workloads, with the range over workloads "
          "in brackets.", ""]
    header = ["Executable"] + [f"{c}<br>{fam} {val}" for c in compilers for fam, val in columns]
    rows = []
    for exe in exes:
        row = [f"`{exe}`"]
        for c in compilers:
            for fam, val in columns:
                ds = [d["timestep_ms"] for (cc, e, f_, v, _), pair in pairs.items()
                      if (cc, e, f_, v) == (c, exe, fam, val)
                      for d in [deltas(pair)] if d and "timestep_ms" in d]
                row.append(f"{fmt_pct(sum(ds) / len(ds), th)} [{min(ds):+.0f} … {max(ds):+.0f}]"
                           if ds else "–")
        rows.append(row)
    L += md_table(header, rows, ["---"] + [":---:"] * (len(header) - 1)) + [""]

    # ---- details per executable
    L += ["## Results per executable", ""]
    for exe in exes:
        L += [f"### `{exe}`", ""]
        for c in compilers:
            for fam in args.families:
                vals = FAMILIES[fam]
                header = ["Workload"]
                for val in vals:
                    header += [f"{fam} {val}<br>ref step (ms)", "Δ step", "Δ INV", "Δ DIR"]
                rows = []
                for wl in args.workloads:
                    row, any_data = [fmt_workload(wl)], False
                    for val in vals:
                        pair = pairs.get((c, exe, fam, val, wl), {})
                        d = deltas(pair) or {}
                        ref = pair.get("reference")
                        any_data |= bool(pair)
                        row += [f"{ref['timestep_ms']:.2f}" if ref else "–"]
                        row += [fmt_pct(d.get(k), th) for k, _, _ in METRICS]
                    if any_data:
                        rows.append(row)
                if not rows:
                    continue
                L += [f"#### {c}" + (f" — {fam}" if len(args.families) > 1 else ""), ""]
                L += md_table(header, rows, ["---"] + ["---:"] * (len(header) - 1)) + [""]
                imgs = [(val, plots[c].get((exe, fam, val))) for val in vals]
                imgs = [(val, p) for val, p in imgs if p]
                if imgs:
                    L += md_table([f"{fam} {val}" for val, _ in imgs],
                                  [[md_image(p, base, f"{c} {exe} {fam} {v}") for v, p in imgs]],
                                  [":---:"] * len(imgs)) + [""]
        if compare:
            for fam in args.families:
                imgs = [(val, compare.get((exe, fam, val))) for val in FAMILIES[fam]]
                imgs = [(val, p) for val, p in imgs if p]
                if imgs:
                    L += [f"#### {' vs '.join(compilers)} — time step", ""]
                    L += md_table([f"{fam} {val}" for val, _ in imgs],
                                  [[md_image(p, base, f"compare {exe} {fam} {v}") for v, p in imgs]],
                                  [":---:"] * len(imgs)) + [""]

    # ---- failures
    if failures or missing:
        L += ["## Failed or missing runs", ""]
        problems = {}  # (compiler, exe, workload, problem) -> {case: [variants]}
        for f in failures:
            key = (f["compiler"], f["exe"], f["workload"], f["reason"])
            problems.setdefault(key, {}).setdefault(f"{f['family']} {f['value']}", []).append(f["variant"])
        for c, exe, fam, val, wl, var in missing:
            problems.setdefault((c, exe, wl, "no result file"), {}).setdefault(f"{fam} {val}", []).append(var)
        rows = []
        for (c, exe, wl, problem), cases in problems.items():
            runs = ", ".join(f"{case} ({'both variants' if len(vs) == len(VARIANTS) else ', '.join(vs)})"
                             for case, vs in cases.items())
            rows.append([c, f"`{exe}`", fmt_workload(wl), runs, problem])
        L += md_table(["Compiler", "Executable", "Workload", "Runs", "Problem"], rows) + [""]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(L))
    print(f"report: wrote {out_path}")
    return 0


# --------------------------------------------------------------------------- CLI

def parse_workloads(spec):
    out = []
    for item in spec.split(","):
        parts = item.strip().split("/")
        if len(parts) != 3 or not all(p.isdigit() for p in parts):
            raise argparse.ArgumentTypeError(f"bad workload {item!r}, expected T/F/L e.g. 79/10/10")
        out.append(tuple(int(p) for p in parts))
    return out


def parse_list(choices):
    def parse(spec):
        items = [s.strip() for s in spec.split(",") if s.strip()]
        full = [c for item in items for c in choices if c == item or c.endswith("-" + item)]
        bad = [i for i in items if not any(c == i or c.endswith("-" + i) for c in choices)]
        if bad:
            raise argparse.ArgumentTypeError(f"unknown {bad}, choose from {choices}")
        return list(dict.fromkeys(full))
    return parse


def main(argv=None):
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--results-dir", dest="results_root", type=Path, default=RESULTS_DIR,
                        help=f"root of the output files, one subfolder per compiler "
                             f"(default: {RESULTS_DIR})")
    common.add_argument("--exes", type=parse_list(EXES), default=EXES,
                        help="comma-separated executables, full names or suffixes like gpu-dp")
    common.add_argument("--families", type=parse_list(list(FAMILIES)), default=list(FAMILIES),
                        help="comma-separated parameter families: nproma,callmode")
    common.add_argument("--workloads", type=parse_workloads, default=WORKLOADS,
                        help="comma-separated T/F/L points (default: "
                             + ",".join("/".join(map(str, w)) for w in WORKLOADS) + ")")

    with_compiler = argparse.ArgumentParser(add_help=False)
    with_compiler.add_argument("--compiler", choices=COMPILERS, default="nvidia",
                               help="compiler of the executables; results go in "
                                    "<results-dir>/<compiler> (default: nvidia)")

    plotting = argparse.ArgumentParser(add_help=False)
    plotting.add_argument("--plots-dir", dest="plots_root", type=Path, default=PLOTS_DIR,
                          help=f"root of the plots (default: {PLOTS_DIR})")
    plotting.add_argument("--last-steps", type=int, default=7,
                          help="number of final time steps averaged (default: 7; 0 = all)")
    plotting.add_argument("--format", choices=["png", "pdf", "svg"], default="png")
    plotting.add_argument("--dpi", type=int, default=150)

    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="mode", required=True)

    p = sub.add_parser("profile", parents=[common, with_compiler], help="run the executables")
    p.add_argument("--bin-dir", help="directory of the executables (default: build-<compiler>/bin "
                                     "searched upwards from the working and source directories)")
    p.add_argument("--force", action="store_true", help="rerun even if a real result exists")
    p.add_argument("--dry-run", action="store_true", help="print the commands only")
    p.add_argument("--niter", type=int, help="passed as -n")
    p.add_argument("--niter-warmup", type=int, help="passed as --niter-warmup")
    p.set_defaults(func=mode_profile)

    p = sub.add_parser("placeholder", parents=[common, with_compiler], help="write fake output files")
    p.add_argument("--seed", type=int, default=42)
    p.set_defaults(func=mode_placeholder)

    p = sub.add_parser("plot", parents=[common, with_compiler, plotting],
                       help="plot the output files of one compiler")
    p.set_defaults(func=mode_plot)

    p = sub.add_parser("compare", parents=[common, plotting],
                       help="plot nvidia and intel results together, in <plots-dir>/compare")
    p.add_argument("--metric", choices=[m[0] for m in METRICS], default="timestep_ms",
                   help="timing to compare (default: timestep_ms)")
    p.set_defaults(func=mode_compare)

    p = sub.add_parser("report", parents=[common, plotting],
                       help="regenerate the plots and write a markdown report for all compilers")
    p.add_argument("--output", type=Path,
                   help="report file (default: <plots-dir>/report.md)")
    p.add_argument("--threshold", type=float, default=10.0,
                   help="changes of at least this many percent are shown in bold (default: 10)")
    p.set_defaults(func=mode_report)

    args = parser.parse_args(argv)
    if hasattr(args, "compiler"):
        args.results_dir = args.results_root / args.compiler
    if hasattr(args, "plots_root") and hasattr(args, "compiler"):
        args.plots_dir = args.plots_root / args.compiler
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
