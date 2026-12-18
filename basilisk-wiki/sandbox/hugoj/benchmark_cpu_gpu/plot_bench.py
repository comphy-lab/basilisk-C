import os
import re
import argparse
import colorsys
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

# ── Configuration ─────────────────────────────────────────────────────────────

PLOT_SPEEDUP = False

# Backends recognised in the data files; plotted on two axes:
# axis 0 = cpu, axis 1 = all other backends (gpu, cuda, hip)
BACKENDS = ["cpu", "gpu", "cuda", "hip", "metal"]
NAXES = 2

# Width ratio [cpu, others]: right plot gets twice the space
AX_WIDTH_RATIOS = [1, 2]

# Same machine, different backends → same hue, different lightness
# (gpu lightest → hip darkest)
BACKEND_LIGHTNESS = {"gpu": 0.65, "cuda": 0.45, "hip": 0.30, "metal": 0.5}
# Display name per backend in labels and axis title
BACKEND_LABEL = {"gpu": "opengl", "cuda": "cuda", "hip": "hip", "metal": "metal"}

MACHINES = ["sandbox", "local", "home", "JZ", "bigfoot"]  # "bigfoot_NV100","JZ_NV100"
MACHINES = ["sandbox", "local", "JZ", "bigfoot", "BF_MI210", "appleM2_10gpu"]
GPU_NAMES = {
    "sandbox": "RTX4090",
    "local": "RTX1000",
    "home": "RTX4080",
    "bigfoot": "V100",
    "JZ": "A100",
    "ADAmi250x": "mi250x",
    "BF_MI210": "MI210",
    "appleM2_10gpu": "M2",
}
CPU_NAMES = {"local": "Ultra_265Hx8", "home": "R7x8", "sandbox": "i7x8"}

# Colour palette (one colour per machine, cycles if more machines than colours)
PALETTE = plt.cm.tab10.colors

BASELINE_MACHINE = "sandbox"
BASELINE_BACKEND = "gpu"  # == openGL

FILES = {
    "local": "results_bench_local_turbulence",
    "home": "results_bench_home_turbulence",
    "sandbox": "results_bench_sandbox_turbulence",
    "bigfoot": "result_bench_bigfoot_turbulence_cuda",
    "JZ": "result_bench_JZ_turbulence_cuda",
    "ADAmi250x": "results_bench_ADAmi250x_hip",
    "appleM2_10gpu": "results_bench_appleM2_turbulence",
    "BF_MI210": "result_bench_bigfoot_turbulence_hip",
}

CASE = "turbulence"

# ── Helpers ───────────────────────────────────────────────────────────────────


def shade(color, lightness):
    """Return the same hue/saturation at a new HLS lightness (0=black, 1=white)."""
    r, g, b = color
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    return colorsys.hls_to_rgb(h, lightness, s)


def check_line_speed(line: str) -> float | None:
    if line.startswith("#"):
        m = re.search(r"([\d.eE+\-]+)\s+points\.step/s", line)
        if m:
            return float(m.group(1))
        else:
            return None


def parse_file(filepath: str) -> dict:
    results = {}
    filename = filepath.split("/")[-1].split("_")
    with open(filepath, "r") as f:
        lines = f.readlines()

    current_backend = None
    current_resolution = None

    # If the backend comes from the filename, set it once before the loop
    if filename[2] not in ["home", "local", "sandbox", "appleM2", "amd"]:
        current_backend = filename[-1]
        if current_backend not in BACKENDS:
            raise Exception(f"Backend {current_backend} not recognized")
        results[current_backend] = {}

    for line in lines:
        line = line.strip()

        # Match backend from file content
        if filename[2] in ["home", "local", "sandbox", "appleM2"]:
            if line in BACKENDS:
                current_backend = line
                if current_backend not in results:
                    results[current_backend] = {}  # ← only initialise once

        # Match resolution (standalone integer)
        if re.fullmatch(r"\d+", line):
            current_resolution = int(line)

        # Match the summary comment line with speed
        elif line.startswith("#") and "points.step/s" in line:
            match = re.search(r"([\d.e+]+)\s+points\.step/s", line)
            if match and current_backend and current_resolution is not None:
                results[current_backend][current_resolution] = float(match.group(1))

    return results


def get_all_res(data):
    all_res = []
    for machine in data.keys():
        for backend in data[machine].keys():
            res = list(data[machine][backend].keys())
            if len(res) > len(all_res):
                all_res = res
    return all_res


data = {}
for machine in MACHINES:
    data[machine] = parse_file(FILES[machine])

if PLOT_SPEEDUP:
    nrow = 2
    width = 9
    height = 6
else:
    nrow = 1
    width = 10
    height = 6
fig, axes = plt.subplots(
    nrow,
    NAXES,
    figsize=(width, height),
    constrained_layout=True,
    gridspec_kw={"width_ratios": AX_WIDTH_RATIOS},
)
machine_colors = {m: PALETTE[i % len(PALETTE)] for i, m in enumerate(MACHINES)}
baseline = data[BASELINE_MACHINE][BASELINE_BACKEND]
baseline_speeds = list(baseline.values())

all_res = get_all_res(data)

maxspeed = 0.0

if PLOT_SPEEDUP:
    base_ax_speed = axes[0, :]
    base_ax_speedup = axes[1, :]
else:
    base_ax_speed = axes

# log grid
for k in range(NAXES):
    base_ax_speed[k].set_axisbelow(True)
    base_ax_speed[k].grid(axis="y", which="both")

# One slot per (machine, backend) pair on each axis
pairs_per_ax = {ax: [] for ax in range(NAXES)}
for machine in data.keys():
    if machine == "appleM2_10gpu":
        print(data[machine])
    for backend in data[machine].keys():
        print(machine, backend)
        pairs_per_ax[0 if backend == "cpu" else 1].append((machine, backend))

for ax_idx, pairs in pairs_per_ax.items():
    ax_speed = base_ax_speed[ax_idx]
    ax_speed.set_yscale("log", base=10)
    ax_speed.set_title("cpu" if ax_idx == 0 else "opengl / cuda / hip")
    ax_speed.set_xticks(np.arange(len(all_res)))
    ax_speed.set_xticklabels([str(int(r)) + "²" for r in all_res], rotation=45)
    if PLOT_SPEEDUP:
        ax_speedup = base_ax_speedup[ax_idx]

    group_width = 0.8 / len(pairs)
    for slot, (machine, backend) in enumerate(pairs):
        # ── speed ──
        speeds = list(data[machine][backend].values())
        offset = (slot - len(pairs) / 2 + 0.5) * group_width
        x = np.arange(len(speeds))
        if backend == "cpu":
            color = machine_colors[machine]
            label = CPU_NAMES[machine]
        else:
            color = shade(machine_colors[machine], BACKEND_LIGHTNESS[backend])
            label = f"{GPU_NAMES[machine]}({BACKEND_LABEL[backend]})"  # e.g. A100(cuda)
        ax_speed.bar(
            x + offset,
            speeds,
            group_width,
            label=label,
            color=color,
            linewidth=0.5,
        )
        for speed in speeds:
            if speed > maxspeed:
                maxspeed = speed

        if PLOT_SPEEDUP:
            # ── speedup ──
            speedups = np.zeros(len(speeds))
            for k in range(len(speeds)):
                if k >= len(baseline_speeds):
                    speedups[k] = 0  # no data for baseline at this resolution
                else:
                    speedups[k] = speeds[k] / baseline_speeds[k]
            if not (machine == BASELINE_MACHINE and backend == BASELINE_BACKEND):
                ax_speedup.bar(
                    x + offset,
                    speedups,
                    group_width,
                    label=label,
                    color=color,
                    edgecolor="white",
                    linewidth=0.5,
                )
                ax_speedup.set_xticks(np.arange(len(all_res)))
                ax_speedup.set_xticklabels([str(int(r)) for r in all_res], rotation=45)

for ax_idx in range(NAXES):
    base_ax_speed[ax_idx].set_ylim([1e5, 1.1 * maxspeed])
    base_ax_speed[ax_idx].legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.1),
        fancybox=True,
        shadow=True,
        ncol=2,
    )
    if PLOT_SPEEDUP:
        base_ax_speedup[ax_idx].set_ylim([0, 1.2])
base_ax_speed[0].set_ylabel("speed (points.step/s)")
if PLOT_SPEEDUP:
    base_ax_speedup[1].set_ylabel("speedup (vs RTX4090 OpenGL)")

fig.savefig(f"bench_{CASE}.png", dpi=150)  # , bbox_inches="tight")
plt.show()
