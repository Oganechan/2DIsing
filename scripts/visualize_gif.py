import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import argparse
import glob
import os


def read_snapshot(filepath):
    with open(filepath, "r") as f:
        lines = f.readlines()

    temp = 0.0
    conc = 0.0
    frust = 0.0
    for line in lines:
        if "Temperature:" in line:
            temp = float(line.split(":")[1])
        elif "Concentration:" in line:
            conc = float(line.split(":")[1])
        elif "Frustration parameter:" in line:
            frust = float(line.split(":")[1])

    coords = []
    spins = []

    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        if len(parts) >= 4:
            try:
                x = float(parts[0])
                y = float(parts[1])
                spin = float(parts[2])
                magnetic = int(float(parts[3]))
                if magnetic:
                    coords.append([x, y])
                    spins.append(spin)
            except (ValueError, IndexError):
                continue

    return temp, conc, frust, np.array(coords), np.array(spins)


parser = argparse.ArgumentParser()
parser.add_argument("dirpath", type=str)
parser.add_argument("-o", "--output", type=str, default="animation.gif")
parser.add_argument("--fps", type=int, default=10)
parser.add_argument("--cmap", type=str, default="PiYG")
parser.add_argument("--marker", type=str, default="s")
parser.add_argument("--size", type=float, default=80)
parser.add_argument("--edgecolor", type=str, default="black")
parser.add_argument("--linewidth", type=float, default=0.3)
args = parser.parse_args()

all_files = sorted(glob.glob(os.path.join(args.dirpath, "snapshot*.txt")))

if not all_files:
    print(f"Нет файлов в {args.dirpath}")
    exit()

temps, concs, frusts = [], [], []
spins_sequence = []
coords_sequence = []

for f in all_files:
    temp, conc, frust, coords, spins = read_snapshot(f)
    temps.append(temp)
    concs.append(conc)
    frusts.append(frust)
    coords_sequence.append(coords)
    spins_sequence.append(spins)

ref_coords = coords_sequence[0]
static_coords = all(np.allclose(c, ref_coords) for c in coords_sequence)

all_spins = np.concatenate(spins_sequence)
vmin, vmax = np.min(all_spins), np.max(all_spins)
if vmin == vmax:
    vmin -= 0.5
    vmax += 0.5

fig, ax = plt.subplots(figsize=(8, 8))
ax.set_aspect('equal')

if static_coords:
    x, y = ref_coords[:, 0], ref_coords[:, 1]
    sc = ax.scatter(
        x, y,
        c=spins_sequence[0],
        cmap=args.cmap,
        vmin=vmin,
        vmax=vmax,
        s=args.size,
        marker=args.marker,
        edgecolors=args.edgecolor,
        linewidths=args.linewidth
    )
    ax.set_title(f"T = {temps[0]:.3f}, c = {concs[0]:.2f}, r = {frusts[0]:.2f}")

    def update(frame):
        sc.set_array(spins_sequence[frame])
        ax.set_title(f"T = {temps[frame]:.3f}, c = {concs[frame]:.2f}, r = {frusts[frame]:.2f}")
        return [sc]
else:
    ax.set_xlim(ref_coords[:, 0].min() - 0.5, ref_coords[:, 0].max() + 0.5)
    ax.set_ylim(ref_coords[:, 1].min() - 0.5, ref_coords[:, 1].max() + 0.5)

    def update(frame):
        ax.clear()
        c = coords_sequence[frame]
        s = spins_sequence[frame]
        ax.scatter(
            c[:, 0], c[:, 1],
            c=s,
            cmap=args.cmap,
            vmin=vmin, vmax=vmax,
            s=args.size,
            marker=args.marker,
            edgecolors=args.edgecolor,
            linewidths=args.linewidth
        )
        ax.set_title(f"T = {temps[frame]:.3f}, c = {concs[frame]:.2f}, r = {frusts[frame]:.2f}")
        ax.set_aspect('equal')
        ax.set_xlim(ref_coords[:, 0].min() - 0.5, ref_coords[:, 0].max() + 0.5)
        ax.set_ylim(ref_coords[:, 1].min() - 0.5, ref_coords[:, 1].max() + 0.5)
        return []

anim = FuncAnimation(fig, update, frames=len(spins_sequence), interval=100, blit=static_coords)
anim.save(args.output, writer="pillow", fps=args.fps)
print(f"Сохранено в {args.output}")