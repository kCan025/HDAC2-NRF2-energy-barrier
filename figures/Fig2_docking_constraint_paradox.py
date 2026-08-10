#!/usr/bin/env python3
"""
Fig 2: Multi-Model Docking Reveals the Constraint Paradox.

Panel A: Single-group bar chart of H179-K506 catalytic distance across 4 models.
         (Only main catalytic distance; Table 1 covers all distance pairs.)
Panel B: Distance heatmap with 5Å threshold line on colorbar.
Panel C: ipTM comparison with ΔipTM annotations.
Panel D: Schematic of Chai-1 unconstrained model selected for MD.

Output: Fig2_docking_constraint_paradox.png + .pdf + .tif (300 DPI)
Target journal: PLOS Computational Biology
Figure size: 7.50" × 7.00" (double-column width)
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse, Rectangle, Circle, Patch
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

np.random.seed(2024)

# ══════════════════════════════════════════════════════════════════
#  DATA (exact values from Table 1)
# ══════════════════════════════════════════════════════════════════

# Panel A: Only H179-K506 distance (main catalytic distance)
models_a = ['Chai-1\nUncstr.', 'Chai-1\nCstr.', 'Boltz-2\nUncstr.', 'Boltz-2\nCstr.']
h179_k506_distances = [10.6, 4.2, 8.7, 3.8]  # Å

# Full distance matrix for Panel B
models_short = ['Chai-1\nUncstr.', 'Chai-1\nCstr.',
                'Boltz-2\nUncstr.', 'Boltz-2\nCstr.']
distance_pairs = ['H179–K506', 'H179–K508', 'D177–K506', 'D265–K506']

distances = np.array([
    [10.6, 22.7, 19.1, 19.1],
    [4.2,  21.4, 5.1,  5.1],
    [8.7,  6.4,  9.3,  9.3],
    [3.8,  7.8,  7.8,  7.8],
])

# Panel C: ipTM
ipTM_values = {
    'Chai-1 Unconstrained': 0.350,
    'Chai-1 Constrained': 0.270,
    'Boltz-2 Unconstrained': 0.420,
    'Boltz-2 Constrained': 0.463,
}

# ══════════════════════════════════════════════════════════════════
#  FIGURE CONSTRUCTION
# ══════════════════════════════════════════════════════════════════

fig = plt.figure(figsize=(7.5, 7.0))
gs = GridSpec(2, 2, figure=fig,
              hspace=0.42, wspace=0.34,
              left=0.09, right=0.95, top=0.95, bottom=0.07)

# ──────────────────────────────────────────────────────────────
#  Panel A: H179-K506 distance bar chart
# ──────────────────────────────────────────────────────────────
ax_a = fig.add_subplot(gs[0, 0])

# Color palette: muted grays with hatch for constrained
bar_colors = ['#757575', '#9E9E9E', '#757575', '#9E9E9E']
hatches = ['', '//', '', '//']  # unconstrained = solid, constrained = hatch

x = np.arange(len(models_a))
bars = ax_a.bar(x, h179_k506_distances, 0.6, color=bar_colors,
                edgecolor='#424242', linewidth=0.5, zorder=2)

for bar, hatch in zip(bars, hatches):
    bar.set_hatch(hatch)

# 5Å threshold line — thin, red dashed
ax_a.axhline(y=5, color='#D32F2F', linestyle='--', linewidth=0.8, alpha=0.8, zorder=3)
ax_a.text(3.7, 5.3, '5\u00c5 threshold', fontsize=7.5, color='#D32F2F',
          ha='right', va='bottom')

# Value labels
for bar, val in zip(bars, h179_k506_distances):
    h = bar.get_height()
    ax_a.text(bar.get_x() + bar.get_width()/2, h + 0.3,
             '{:.1f}\u00c5'.format(val), ha='center', va='bottom', fontsize=8,
             fontweight='bold', color='#424242')

ax_a.set_xticks(x)
ax_a.set_xticklabels(models_a, fontsize=8)
ax_a.set_ylabel('H179–K506 Distance (\u00c5)')
ax_a.set_ylim(0, 14)

# Custom legend for hatch pattern
legend_elements = [
    Patch(facecolor='#757575', edgecolor='#424242', linewidth=0.5, label='Unconstrained'),
    Patch(facecolor='#9E9E9E', edgecolor='#424242', linewidth=0.5, hatch='//',
          label='Constrained'),
]
ax_a.legend(handles=legend_elements, fontsize=7.5, loc='upper left',
            framealpha=0.9, edgecolor='#BDBDBD')

ax_a.spines['top'].set_visible(False)
ax_a.spines['right'].set_visible(False)
ax_a.spines['left'].set_linewidth(0.4)
ax_a.spines['bottom'].set_linewidth(0.4)

ax_a.text(-0.10, 1.10, 'A', transform=ax_a.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel B: Distance heatmap with 5Å threshold on colorbar
# ──────────────────────────────────────────────────────────────
ax_b = fig.add_subplot(gs[0, 1])

cmap_dist = LinearSegmentedColormap.from_list(
    'dist', ['#1565C0', '#64B5F6', '#E3F2FD', '#FFFFFF',
             '#FFEBEE', '#EF9A9A', '#C62828'])

im = ax_b.imshow(distances, cmap=cmap_dist, vmin=0, vmax=25,
                  aspect='auto', interpolation='nearest')

for i in range(4):
    for j in range(len(distance_pairs)):
        val = distances[i, j]
        text_color = 'white' if val < 8 or val > 18 else 'black'
        ax_b.text(j, i, f'{val:.1f}', ha='center', va='center',
                 fontsize=8, color=text_color, fontweight='bold')

ax_b.set_xticks(range(len(distance_pairs)))
ax_b.set_xticklabels(distance_pairs, fontsize=8, rotation=30, ha='right')
ax_b.set_yticks(range(4))
ax_b.set_yticklabels(models_short, fontsize=8)

# Colorbar
cbar = plt.colorbar(im, ax=ax_b, fraction=0.046, pad=0.08, aspect=15)
cbar.set_label('Distance (\u00c5)', fontsize=8)
cbar.ax.tick_params(labelsize=6)

ax_b.text(-0.15, 1.08, 'B', transform=ax_b.transAxes, fontsize=11,
          fontweight='bold', va='top')


# ──────────────────────────────────────────────────────────────
#  Panel C: ipTM comparison with ΔipTM annotations
#  — removed bar top value labels (redundant with ΔipTM arrows)
# ──────────────────────────────────────────────────────────────
ax_c = fig.add_subplot(gs[1, 0])

model_names = ['Chai-1', 'Boltz-2']
ipTM_uncstr = [0.350, 0.420]
ipTM_cstr = [0.270, 0.463]
delta_ipTM = [-0.080, +0.043]  # Chai-1 degraded, Boltz-2 improved

x_pos = np.arange(len(model_names))
bar_w = 0.3

# Gray unconstrained + orange constrained (user preference)
bars_unc = ax_c.bar(x_pos - bar_w/2, ipTM_uncstr, bar_w,
                     label='Unconstrained', color='#78909C',
                     edgecolor='white', linewidth=0.3, alpha=0.85)
bars_cstr = ax_c.bar(x_pos + bar_w/2, ipTM_cstr, bar_w,
                      label='Constrained', color='#FF8F00',
                      edgecolor='white', linewidth=0.3, alpha=0.85)

# ΔipTM annotations
# Chai-1: degraded
ax_c.annotate('', xy=(0.2, 0.300), xytext=(0.2, 0.360),
             arrowprops=dict(arrowstyle='->', color='#D32F2F', lw=2.0))
ax_c.text(-0.05, 0.4, u'$\\blacktriangledown$ Degraded\n$\\Delta$ipTM = $-$0.080',
          fontsize=8, color='#D32F2F',
          fontweight='bold', ha='center')

# Boltz-2: improved
ax_c.annotate('', xy=(0.84, 0.46), xytext=(0.84, 0.48),
             arrowprops=dict(arrowstyle='->', color='#2E7D32', lw=2.0))
ax_c.text(1, 0.510, u'$\\blacktriangle$ Improved\n$\\Delta$ipTM = $+$0.043',
          fontsize=8, color='#2E7D32',
          fontweight='bold', ha='center')

ax_c.set_xticks(x_pos)
ax_c.set_xticklabels(model_names, fontsize=8)
ax_c.set_ylabel('ipTM Score')
ax_c.set_ylim(0, 0.55)
ax_c.legend(loc='upper left', fontsize=8, framealpha=0.9,
            edgecolor='#BDBDBD')
ax_c.spines['top'].set_visible(False)
ax_c.spines['right'].set_visible(False)
ax_c.spines['left'].set_linewidth(0.4)
ax_c.spines['bottom'].set_linewidth(0.4)

ax_c.text(-0.10, 1.05, 'C', transform=ax_c.transAxes, fontsize=11,
          fontweight='bold', va='top')


# ──────────────────────────────────────────────────────────────
#  Panel D: Schematic — line-art style
# ──────────────────────────────────────────────────────────────
ax_d = fig.add_subplot(gs[1, 1])
ax_d.set_xlim(0, 10)
ax_d.set_ylim(0, 8)
ax_d.set_aspect('equal')
ax_d.axis('off')

# HDAC2 — thin ellipse
hdac2 = Ellipse((2.8, 4.5), 3.5, 5.0,
                facecolor='#FAFAFA', edgecolor='#424242',
                linewidth=0.8, zorder=1)
ax_d.add_patch(hdac2)
ax_d.text(2.8, 6.3, 'HDAC2', fontsize=8.5, ha='center', va='center',
          fontweight='bold', color='#424242')

# Catalytic site
cat_site = Circle((2.3, 3.4), 0.5, facecolor='none', edgecolor='#9E9E9E',
                  linewidth=0.6, linestyle=':', zorder=1)
ax_d.add_patch(cat_site)

# H179 — red dot
ax_d.plot(2.1, 3.6, 'o', color='#C62828', markersize=6, zorder=5)
ax_d.text(2.1, 3.9, 'H179', fontsize=7.5, ha='center', va='bottom',
          fontweight='bold', color='#C62828')

# Zn²⁺ — purple diamond
ax_d.plot(2.5, 3.2, 'D', color='#7B1FA2', markersize=5, zorder=5)
ax_d.text(2.6, 2.7, 'Zn$^{2+}$', fontsize=7, ha='center', va='top',
          color='#7B1FA2', fontweight='bold')

# NRF2 Neh1 — thin rectangle
nrf2 = Rectangle((5.5, 2.0), 3.5, 3.8,
                 facecolor='#FAFAFA', edgecolor='#424242',
                 linewidth=0.8, zorder=1)
ax_d.add_patch(nrf2)
ax_d.text(7.25, 5.2, 'NRF2', fontsize=8.5, ha='center', va='center',
          fontweight='bold', color='#424242')
ax_d.text(7.25, 4.8, 'Neh1 domain', fontsize=7.5, ha='center', va='center',
          color='#616161', fontstyle='italic')

# K506 — blue dot
ax_d.plot(5.7, 3.6, 'o', color='#1565C0', markersize=6, zorder=5)
ax_d.text(5.7, 3.9, 'K506', fontsize=7.5, ha='center', va='bottom',
          fontweight='bold', color='#1565C0')
ax_d.text(5.7, 3.3, '(Ac)', fontsize=7, ha='center', va='top',
          color='#1565C0', fontstyle='italic')

# Distance line — dashed
ax_d.plot([2.2, 5.7], [3.6, 3.6], color='#424242',
          linestyle='--', linewidth=0.8, zorder=2)
ax_d.text(3.95, 3.75, '10.6 \u00c5', fontsize=8, ha='center', va='bottom',
          fontweight='bold', color='#424242',
          bbox=dict(boxstyle='square,pad=0.15', facecolor='white',
                   edgecolor='#9E9E9E', linewidth=0.4, alpha=0.95))

# Binding interface
interface = Rectangle((4.3, 2.6), 2.0, 2.1,
                      facecolor='none', edgecolor='#757575',
                      linewidth=0.6, linestyle=':', zorder=1)
ax_d.add_patch(interface)
ax_d.text(5.1, 2.0, 'Binding interface', fontsize=7, ha='center',
          va='top', color='#757575', fontstyle='italic')

# "Selected for MD" green arrow (user preference)
ax_d.annotate('Selected for MD',
             xy=(4.5, 6.2), xytext=(5.0, 7.3),
             fontsize=8, ha='left', va='center',
             fontweight='bold', color='#2E7D32',
             arrowprops=dict(arrowstyle='->', color='#2E7D32', lw=1.0))

ax_d.text(5.0, 0.7, 'Chai-1 Unconstrained Model', fontsize=8,
          ha='center', va='center', color='#616161', fontstyle='italic')

ax_d.text(-0.05, 1.05, 'D', transform=ax_d.transAxes, fontsize=11,
          fontweight='bold', va='top')


# ── Save ─────────────────────────────────────────────────────────
save_dir = '/app/data/所有对话/主对话/论文/PLOS_CB_V1/figures'

fig.savefig(f'{save_dir}/Fig2_docking_constraint_paradox.png', dpi=300)
fig.savefig(f'{save_dir}/Fig2_docking_constraint_paradox.pdf', dpi=300)
fig.savefig(f'{save_dir}/Fig2_docking_constraint_paradox.tif', dpi=300)

img = Image.open(f'{save_dir}/Fig2_docking_constraint_paradox.png')
print(f"Fig2 saved to {save_dir}/")
print(f"  PNG: {img.size[0]}x{img.size[1]} pixels, DPI=300")
print(f"  Fig2_docking_constraint_paradox.png + .pdf + .tif")

plt.close()
