import pandas as pd
import matplotlib.pyplot as plt
import argparse
import numpy as np
from matplotlib.collections import LineCollection

cm = 1 / 2.54

def shorten_segment(p1, p2, cutoff=0.1):
    dx = p2[0] - p1[0]
    dy = p2[1] - p1[1]

    length = (dx**2 + dy**2) ** 0.5

    if length <= 2 * cutoff:
        return None

    ux = dx / length
    uy = dy / length

    p1_new = [p1[0] + cutoff * ux, p1[1] + cutoff * uy]
    p2_new = [p2[0] - cutoff * ux, p2[1] - cutoff * uy]

    return [p1_new, p2_new]

def get_midpoint(p1, p2):
    return [(p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2]

def draw_connections_with_labels(ax, atoms_df, neighbors_df):
    coords = atoms_df.set_index('atom_id')[['x', 'y']].to_dict('index')
    spin_dict = atoms_df.set_index('atom_id')['spin'].to_dict()

    j1_connections = []
    j2_connections = []
    j3_connections = []
    j1_labels = []
    j2_labels = []
    j3_labels = []

    added = set()

    for _, row in neighbors_df.iterrows():
        atom1 = int(row['atom_id'])
        atom2 = int(row['neighbor_id'])
        shell = int(row['shell'])

        if atom1 not in spin_dict or atom2 not in spin_dict:
            continue
        if spin_dict[atom1] == 0 or spin_dict[atom2] == 0:
            continue

        edge = tuple(sorted((atom1, atom2)))

        if edge in added:
            continue

        added.add(edge)

        if atom1 not in coords or atom2 not in coords:
            continue

        p1 = [coords[atom1]['x'], coords[atom1]['y']]
        p2 = [coords[atom2]['x'], coords[atom2]['y']]

        original_mid = get_midpoint(p1, p2)

        segment = shorten_segment(p1, p2, cutoff=0.15)

        if segment is None:
            continue

        if shell == 0:
            j1_connections.append(segment)
            j1_labels.append(original_mid)
        elif shell == 1:
            j2_connections.append(segment)
            j2_labels.append(original_mid)
        elif shell == 2:
            j3_connections.append(segment)
            j3_labels.append(original_mid)

    if j1_connections:
        lc1 = LineCollection(j1_connections, colors='black', linewidths=1.3, alpha=0.9, zorder=1)
        ax.add_collection(lc1)

    if j2_connections:
        lc2 = LineCollection(j2_connections, colors='black', linewidths=1.1, linestyles='dashed', alpha=0.5, zorder=1)
        ax.add_collection(lc2)
        
    if j3_connections:
        lc3 = LineCollection(j3_connections, colors='black', linewidths=1.1, linestyles='dashed', alpha=0.5, zorder=1)
        ax.add_collection(lc3)

    if args.labels:
        for mid in j1_labels:
            ax.text(mid[0], mid[1], r'$J_1$', fontname='Times New Roman', fontsize=14, fontweight='bold',
                    ha='center', va='center', color='black',
                    bbox=dict(boxstyle='round,pad=0.05', facecolor='white', 
                            edgecolor='none', alpha=1.0), zorder=3)

        for mid in j2_labels:
            ax.text(mid[0], mid[1], r'$J_2$', fontname='Times New Roman', fontsize=14, fontweight='bold',
                    ha='center', va='center', color='black',
                    bbox=dict(boxstyle='round,pad=0.05', facecolor='white', 
                            edgecolor='none', alpha=1.0), zorder=3)
            
        for mid in j3_labels:
            ax.text(mid[0], mid[1], r'$J_3$', fontname='Times New Roman', fontsize=14, fontweight='bold',
                    ha='center', va='center', color='black',
                    bbox=dict(boxstyle='round,pad=0.05', facecolor='white', 
                            edgecolor='none', alpha=1.0), zorder=3)

def plot_lattice_plain(atoms_df, neighbors_df, output_file):

    fig, ax = plt.subplots(figsize=(12 * cm, 8 * cm), dpi=100)

    draw_connections_with_labels(ax, atoms_df, neighbors_df)
    spins = np.sign(atoms_df["spin"].values)

    up_mask = spins > 0
    down_mask = spins < 0
    
    use_spins = (
        "spin" in atoms_df.columns
        and not np.allclose(atoms_df["spin"], 0)
    )
    

    if use_spins:

        x = atoms_df["x"].values
        y = atoms_df["y"].values

        u = np.zeros(len(atoms_df))
        v = atoms_df["spin"].values

        ax.quiver(
            x[up_mask],
            y[up_mask],
            u[up_mask],
            v[up_mask],
            pivot='mid',
            angles='xy',
            scale_units='xy',
            scale=2.0,
            width=0.015,
            headwidth=4,
            headlength=5,
            headaxislength=4,
            color='black',
            zorder=3
        )
        
        ax.quiver(
            x[down_mask],
            y[down_mask],
            u[down_mask],
            v[down_mask],
            pivot='mid',
            angles='xy',
            scale_units='xy',
            scale=2.0,
            width=0.015,
            headwidth=4,
            headlength=5,
            headaxislength=4,
            facecolor='white',
            edgecolor='black',
            linewidth=1.2,
            zorder=3
        )

    else:

        ax.scatter(
            atoms_df['x'],
            atoms_df['y'],
            color='#004586',
            s=110,
            alpha=1,
            zorder=2,
            edgecolors='none'
        )

    ax.set_axis_off()
    ax.set_aspect('equal')

    margin = 0.3

    ax.set_xlim(
        atoms_df['x'].min() - margin,
        atoms_df['x'].max() + margin
    )

    ax.set_ylim(
        atoms_df['y'].min() - margin,
        atoms_df['y'].max() + margin
    )

    plt.tight_layout(pad=0.3)

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches='tight',
        pad_inches=0.1
    )

    plt.close()

parser = argparse.ArgumentParser()
parser.add_argument('--atoms', '-a', type=str, default='atom_positions.csv')
parser.add_argument('--neighbors', '-n', type=str, default='neighbors.csv')
parser.add_argument('--output', '-o', type=str, default='lattice')
parser.add_argument('--labels', action="store_true")

args = parser.parse_args()

atoms_df = pd.read_csv(args.atoms)
neighbors_df = pd.read_csv(args.neighbors)

base_name = args.output.rsplit('.', 1)[0] if '.' in args.output else args.output
plain_file = f"{base_name}_plain.png"

plot_lattice_plain(atoms_df, neighbors_df, plain_file)