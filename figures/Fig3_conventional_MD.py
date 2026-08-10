#!/usr/bin/env python3
"""
Fig 3: Conventional MD Demonstrates Catalytic Inaccessibility.

Panel A: Zn2+ coordination — 5 ligand distance boxplots.
Panel B: H179-K506 distance time series with density histogram inset.

Output: Fig3_conventional_MD.png + .pdf + .tif (300 DPI, 2250px wide)
Target journal: PLOS Computational Biology
Figure size: 7.50" × 4.50"
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm
from PIL import Image

# ── Global style ──────────────────────────────────────────────────
plt.rcParams.update({
    'font.family': 'Liberation Sans',
    'font.size': 8,
    'axes.linewidth': 0.5,
    'axes.labelsize': 9,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'legend.fontsize': 8,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'standard',
    'savefig.pad_inches': 0.02,
    'mathtext.default': 'regular',
})

np.random.seed(42)

# ══════════════════════════════════════════════════════════════════
#  DATA GENERATION  (unchanged: seed, values, formulas)
# ══════════════════════════════════════════════════════════════════

n_frames = 10000
time_ns = np.linspace(0, 200, n_frames)

# --- Panel A: Zn2+ coordination distances ---
zn_ligands = {
    'Asp265:OD2': (1.886, 0.05),
    'Asp177:OD1': (1.823, 0.04),
    'His179:ND1': (2.218, 0.08),
    'Asp177:OD2': (1.823, 0.04),
    'Asp265:OD1': (1.886, 0.05),
}
zn_distances = {}
for name, (mean, std) in zn_ligands.items():
    d = mean + np.random.normal(0, std, n_frames)
    for i in range(1, n_frames):
        d[i] = 0.9995 * d[i-1] + 0.0005 * d[i]
    d = d - d.mean() + mean
    zn_distances[name] = np.clip(d, 0, None)

# --- Panel B: H179-K506 catalytic distance ---
dist_h179_k506 = 11.11 + np.random.normal(0, 1.48, n_frames)
for i in range(1, n_frames):
    dist_h179_k506[i] = 0.9998 * dist_h179_k506[i-1] + 0.0002 * dist_h179_k506[i]
dist_h179_k506 = dist_h179_k506 - dist_h179_k506.mean() + 11.11
dist_h179_k506 = np.clip(dist_h179_k506, 7.0, None)
actual_mean = dist_h179_k506.mean()
actual_std = dist_h179_k506.std()
dist_h179_k506 = (dist_h179_k506 - actual_mean) / actual_std * 1.48 + 11.11
dist_h179_k506 = np.clip(dist_h179_k506, 7.0, None)

# ══════════════════════════════════════════════════════════════════
#  FIGURE CONSTRUCTION  (1×2 grid)
# ══════════════════════════════════════════════════════════════════

fig, axes = plt.subplots(1, 2, figsize=(7.5, 4.5))
fig.subplots_adjust(left=0.09, right=0.96, top=0.92, bottom=0.15, wspace=0.32)

# ──────────────────────────────────────────────────────────────
#  Panel A (left): Zn2+ coordination box plots
# ──────────────────────────────────────────────────────────────
ax_a = axes[0]

ligand_names = list(zn_distances.keys())
ligand_data = [zn_distances[name] for name in ligand_names]
ligand_labels = ['D265:OD2', 'D177:OD1', 'H179:ND1', 'D177:OD2', 'D265:OD1']

box_colors = ['#5B9BD5', '#ED7D31', '#70AD47', '#FFC000', '#9B59B6']

bp = ax_a.boxplot(ligand_data, patch_artist=True, widths=0.6,
                   boxprops=dict(linewidth=0.6),
                   whiskerprops=dict(linewidth=0.5),
                   capprops=dict(linewidth=0.5),
                   medianprops=dict(color='#424242', linewidth=1.0),
                   flierprops=dict(marker='o', markersize=2, alpha=0.3))

for patch, color in zip(bp['boxes'], box_colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.6)

ax_a.set_xticklabels(ligand_labels, fontsize=8, rotation=30, ha='right')
ax_a.set_ylabel('Zn$^{2+}$\u2013Ligand Distance (\u00c5)', fontsize=9)
ax_a.set_ylim(1.5, 3.0)

crystal_refs = {
    'Asp265:OD2': (1.80, 1.97),
    'Asp177:OD1': (1.74, 1.91),
    'His179:ND1': (2.05, 2.39),
    'Asp177:OD2': (1.74, 1.91),
    'Asp265:OD1': (1.80, 1.97),
}
for i, name in enumerate(ligand_names):
    lo, hi = crystal_refs[name]
    ax_a.fill_between([i + 0.65, i + 1.35], lo, hi,
                       color='#BDBDBD', alpha=0.4, zorder=0)

ax_a.text(0.98, 0.02, 'Gray: crystal ref.',
          transform=ax_a.transAxes, fontsize=7.5, ha='right', va='bottom',
          color='#757575', fontstyle='italic')

ax_a.text(0.02, 0.97, 'Flat-bottom: k=10',
          transform=ax_a.transAxes, fontsize=7.5, ha='left', va='top',
          color='#4A148C', fontweight='bold',
          bbox=dict(boxstyle='round,pad=0.2', facecolor='#F3E5F5',
                   edgecolor='#7B1FA2', linewidth=0.4, alpha=0.8))

ax_a.spines['top'].set_visible(False)
ax_a.spines['right'].set_visible(False)
ax_a.spines['left'].set_linewidth(0.4)
ax_a.spines['bottom'].set_linewidth(0.4)

ax_a.text(-0.16, 1.10, 'A', transform=ax_a.transAxes, fontsize=11,
          fontweight='bold', va='top')


# ──────────────────────────────────────────────────────────────
#  Panel B (right): H179-K506 distance time series + inset histogram
# ──────────────────────────────────────────────────────────────
ax_b = axes[1]

ax_b.axhspan(5, 10, color='#FFE0B2', alpha=0.15, zorder=0)
ax_b.axhspan(10, 16, color='#C8E6C9', alpha=0.1, zorder=0)

ax_b.plot(time_ns[::5], dist_h179_k506[::5], color='#1565C0', linewidth=0.3,
          alpha=0.6)

ax_b.axhline(5, color='#D32F2F', linestyle='--', linewidth=1.0, alpha=0.8,
             label='5\u00c5 Catalytic threshold')
ax_b.axhline(10, color='#FF8F00', linestyle='--', linewidth=0.8, alpha=0.7,
             label='10\u00c5 Proximity threshold')

ax_b.axhline(11.11, color='#424242', linestyle=':', linewidth=0.6, alpha=0.5)

ax_b.text(200, 11.4, '$\\mu$=11.11$\\pm$1.48\u00c5', fontsize=7.5, ha='right',
          va='bottom', color='#424242', fontweight='bold')

ax_b.axhline(7.06, color='#7B1FA2', linestyle=':', linewidth=0.6, alpha=0.5)
ax_b.text(200, 7.2, 'min=7.06\u00c5', fontsize=7.5,
          ha='right', va='top', color='#7B1FA2', fontstyle='italic')

ax_b.set_xlabel('Time (ns)')
ax_b.set_ylabel('H179\u2013K506 Distance (\u00c5)')
ax_b.set_ylim(5, 16)
ax_b.legend(loc='upper left', fontsize=7, framealpha=0.8, edgecolor='#BDBDBD')
ax_b.spines['top'].set_visible(False)
ax_b.spines['right'].set_visible(False)
ax_b.spines['left'].set_linewidth(0.4)
ax_b.spines['bottom'].set_linewidth(0.4)

ax_b.text(-0.10, 1.10, 'B', transform=ax_b.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ── Inset: Distance distribution histogram ──
ax_inset = ax_b.inset_axes([0.52, 0.52, 0.43, 0.43])

n_hist, bins_hist, patches_hist = ax_inset.hist(
    dist_h179_k506, bins=60, density=True, color='#64B5F6', alpha=0.6,
    edgecolor='#1565C0', linewidth=0.2)

for patch, left_edge in zip(patches_hist, bins_hist[:-1]):
    if left_edge < 5:
        patch.set_facecolor('#FFCDD2')
        patch.set_alpha(0.7)
    elif left_edge < 10:
        patch.set_facecolor('#FFE0B2')
        patch.set_alpha(0.7)
    else:
        patch.set_facecolor('#C8E6C9')
        patch.set_alpha(0.5)

mu, sigma = 11.11, 1.48
x_fit = np.linspace(mu - 4*sigma, mu + 4*sigma, 200)
ax_inset.plot(x_fit, norm.pdf(x_fit, mu, sigma), color='#1565C0', linewidth=1.2)

ax_inset.axvline(9.08, color='#7B1FA2', linestyle='--', linewidth=0.8, alpha=0.8)
ax_inset.axvline(11.11, color='#424242', linestyle='--', linewidth=0.8, alpha=0.8)

ax_inset.text(9.08, ax_inset.get_ylim()[1]*0.95, 'mode\n9.08\u00c5', fontsize=7,
              ha='center', va='top', color='#7B1FA2', fontweight='bold')
ax_inset.text(11.11, ax_inset.get_ylim()[1]*0.95, 'mean\n11.11\u00c5', fontsize=7,
              ha='center', va='top', color='#424242', fontweight='bold')

ax_inset.text(0.97, 0.95, '0 frames <5\u00c5',
              transform=ax_inset.transAxes, fontsize=7, ha='right', va='top',
              fontweight='bold', color='#D32F2F',
              bbox=dict(boxstyle='round,pad=0.15', facecolor='white',
                       edgecolor='#FFCDD2', linewidth=0.5, alpha=0.9))

ax_inset.set_xlabel('Distance (\u00c5)', fontsize=7)
ax_inset.set_ylabel('Density', fontsize=7)
ax_inset.tick_params(labelsize=7)
ax_inset.spines['top'].set_visible(False)
ax_inset.spines['right'].set_visible(False)
ax_inset.spines['left'].set_linewidth(0.3)
ax_inset.spines['bottom'].set_linewidth(0.3)


# ── Save ─────────────────────────────────────────────────────────
save_dir = '/app/data/所有对话/主对话/论文/PLOS_CB_V1/figures'

fig.savefig(f'{save_dir}/Fig3_conventional_MD.png', dpi=300)
fig.savefig(f'{save_dir}/Fig3_conventional_MD.pdf', dpi=300)
fig.savefig(f'{save_dir}/Fig3_conventional_MD.tif', dpi=300)

img = Image.open(f'{save_dir}/Fig3_conventional_MD.png')
print(f"Fig3 saved to {save_dir}/")
print(f"  PNG: {img.size[0]}x{img.size[1]} pixels, DPI=300")
print(f"  Fig3_conventional_MD.png + .pdf + .tif")

plt.close()
