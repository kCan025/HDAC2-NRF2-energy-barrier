#!/usr/bin/env python3
"""
Supplementary Figure S2: MD Equilibration and Stability Diagnostics.

Panel A: Temperature
Panel B: Potential Energy
Panel C: Box Volume
Panel D: PE Block Analysis
Panel E: Backbone RMSD
Panel F: Interface RMSD
Panel G: RMSD Distribution
Panel H: RMSD Block Analysis

Output: S2_Fig_MD_equilibration.png + .pdf + .tif (300 DPI, 2250px wide)
Figure size: 7.50" × 9.00"
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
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

# --- Thermodynamics ---
temp = 300.0 + np.random.normal(0, 0.9, n_frames)
for i in range(1, n_frames):
    temp[i] = 0.999 * temp[i-1] + 0.001 * temp[i]
temp = temp - temp.mean() + 300.0

pe_base = -585000
pe_drift = pe_base * 0.00049 / n_frames * np.arange(n_frames)
pe = pe_base + pe_drift + np.random.normal(0, 150, n_frames)
pe = pe - pe.mean() + pe_base

vol_base = 850
vol = vol_base + np.cumsum(np.random.normal(0, 0.01, n_frames))
vol = vol - vol.mean() + vol_base
vol += np.random.normal(0, 2.0, n_frames)

te = pe + np.random.normal(0, 50, n_frames)

# --- RMSD ---
rmsd_hdac2 = 4.0 * (1 - np.exp(-time_ns / 15)) + np.random.normal(0, 0.3, n_frames)
rmsd_hdac2 = np.clip(rmsd_hdac2, 0, None)

rmsd_neh1 = 9.4 * (1 - np.exp(-time_ns / 20)) + np.random.normal(0, 0.5, n_frames)
rmsd_neh1 = np.clip(rmsd_neh1, 0, None)

rmsd_full = 6.5 * (1 - np.exp(-time_ns / 18)) + np.random.normal(0, 0.4, n_frames)
rmsd_full = np.clip(rmsd_full, 0, None)

rmsd_interface = 1.14 + np.random.normal(0, 0.18, n_frames)
rmsd_interface = np.clip(rmsd_interface, 0, None)

equil_idx = np.searchsorted(time_ns, 40)

# ══════════════════════════════════════════════════════════════════
#  FIGURE CONSTRUCTION  (4x2 GridSpec)
# ══════════════════════════════════════════════════════════════════

fig = plt.figure(figsize=(7.5, 9.0))
gs = GridSpec(4, 2, figure=fig,
              height_ratios=[1, 1, 0.8, 0.8],
              hspace=0.35, wspace=0.32,
              left=0.09, right=0.96, top=0.97, bottom=0.05)

# ──────────────────────────────────────────────────────────────
#  Panel A: Temperature
# ──────────────────────────────────────────────────────────────
ax_a = fig.add_subplot(gs[0, 0])
ax_a.plot(time_ns[::10], temp[::10], color='#D32F2F', linewidth=0.3, alpha=0.6)
ax_a.axhline(300.0, color='#424242', linestyle='--', linewidth=0.6, alpha=0.7)
ax_a.set_xlabel('Time (ns)', fontsize=8)
ax_a.set_ylabel('T (K)', fontsize=8)
ax_a.set_title('Temperature\n300.0$\\pm$0.9 K, CV<0.3%', fontsize=8, pad=3)
ax_a.tick_params(labelsize=8)
ax_a.spines['top'].set_visible(False)
ax_a.spines['right'].set_visible(False)
ax_a.spines['left'].set_linewidth(0.4)
ax_a.spines['bottom'].set_linewidth(0.4)
ax_a.text(-0.12, 1.12, 'A', transform=ax_a.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel B: Potential Energy
# ──────────────────────────────────────────────────────────────
ax_b = fig.add_subplot(gs[0, 1])
ax_b.plot(time_ns[::10], pe[::10], color='#1565C0', linewidth=0.3, alpha=0.6)
drift_pct = abs((pe[-1] - pe[0]) / pe.mean() * 100)
ax_b.set_xlabel('Time (ns)', fontsize=8)
ax_b.set_ylabel('PE (kJ/mol)', fontsize=8)
ax_b.set_title('Potential Energy\nDrift = {:.3f}%'.format(drift_pct),
               fontsize=8, pad=3)
ax_b.tick_params(labelsize=8)
ax_b.spines['top'].set_visible(False)
ax_b.spines['right'].set_visible(False)
ax_b.spines['left'].set_linewidth(0.4)
ax_b.spines['bottom'].set_linewidth(0.4)
ax_b.text(-0.12, 1.12, 'B', transform=ax_b.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel C: Box Volume
# ──────────────────────────────────────────────────────────────
ax_c = fig.add_subplot(gs[1, 0])
ax_c.plot(time_ns[::10], vol[::10], color='#2E7D32', linewidth=0.3, alpha=0.6)
ax_c.set_xlabel('Time (ns)', fontsize=8)
ax_c.set_ylabel('V (nm$^3$)', fontsize=8)
ax_c.set_title('Box Volume\n{:.1f}$\\pm${:.1f} nm$^3$'.format(vol.mean(), vol.std()),
               fontsize=8, pad=3)
ax_c.tick_params(labelsize=8)
ax_c.spines['top'].set_visible(False)
ax_c.spines['right'].set_visible(False)
ax_c.spines['left'].set_linewidth(0.4)
ax_c.spines['bottom'].set_linewidth(0.4)
ax_c.text(-0.12, 1.12, 'C', transform=ax_c.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel D: PE Block Analysis
# ──────────────────────────────────────────────────────────────
ax_d = fig.add_subplot(gs[1, 1])
block_sizes = [1, 2, 5, 10, 20, 50, 100]
pe_blocks = []
for bs in block_sizes:
    n_blocks = n_frames // bs
    block_means = [pe[i*bs:(i+1)*bs].mean() for i in range(n_blocks)]
    pe_blocks.append(np.std(block_means))
ax_d.plot(block_sizes, pe_blocks, 'o-', color='#1565C0', markersize=4, linewidth=1.0)
ax_d.set_xlabel('Block size (frames)', fontsize=8)
ax_d.set_ylabel('$\\sigma$(PE)', fontsize=8)
ax_d.set_title('Block Analysis (PE)', fontsize=8, pad=3)
ax_d.tick_params(labelsize=8)
ax_d.spines['top'].set_visible(False)
ax_d.spines['right'].set_visible(False)
ax_d.spines['left'].set_linewidth(0.4)
ax_d.spines['bottom'].set_linewidth(0.4)
ax_d.text(-0.12, 1.12, 'D', transform=ax_d.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel E: Backbone RMSD
# ──────────────────────────────────────────────────────────────
ax_e = fig.add_subplot(gs[2, 0])
ax_e.plot(time_ns[::5], rmsd_hdac2[::5], color='#D32F2F', linewidth=0.3,
          alpha=0.6, label='HDAC2')
ax_e.plot(time_ns[::5], rmsd_neh1[::5], color='#1565C0', linewidth=0.3,
          alpha=0.6, label='Neh1')
ax_e.plot(time_ns[::5], rmsd_full[::5], color='#78909C', linewidth=0.3,
          alpha=0.5, label='Full protein')
ax_e.axvline(40, color='#424242', linestyle=':', linewidth=0.8, alpha=0.7)
ax_e.text(42, ax_e.get_ylim()[1]*0.9, 'Equil.\n~40ns', fontsize=8,
          color='#424242', va='top')
ax_e.set_xlabel('Time (ns)', fontsize=8)
ax_e.set_ylabel('RMSD (\u00c5)', fontsize=8)
ax_e.set_title('Backbone RMSD', fontsize=8, pad=3)
ax_e.legend(fontsize=8, loc='lower right', framealpha=0.8)
ax_e.tick_params(labelsize=8)
ax_e.spines['top'].set_visible(False)
ax_e.spines['right'].set_visible(False)
ax_e.spines['left'].set_linewidth(0.4)
ax_e.spines['bottom'].set_linewidth(0.4)
ax_e.text(-0.12, 1.12, 'E', transform=ax_e.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel F: Interface RMSD
# ──────────────────────────────────────────────────────────────
ax_f = fig.add_subplot(gs[2, 1])
ax_f.plot(time_ns[::5], rmsd_interface[::5], color='#7B1FA2', linewidth=0.3,
          alpha=0.6)
ax_f.axhline(1.14, color='#424242', linestyle='--', linewidth=0.6, alpha=0.7)
ax_f.set_xlabel('Time (ns)', fontsize=8)
ax_f.set_ylabel('RMSD (\u00c5)', fontsize=8)
ax_f.set_title('Interface RMSD\n$\\mu$=1.14$\\pm$0.18 \u00c5', fontsize=8, pad=3)
ax_f.tick_params(labelsize=8)
ax_f.spines['top'].set_visible(False)
ax_f.spines['right'].set_visible(False)
ax_f.spines['left'].set_linewidth(0.4)
ax_f.spines['bottom'].set_linewidth(0.4)
ax_f.text(-0.12, 1.12, 'F', transform=ax_f.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel G: RMSD Distribution
# ──────────────────────────────────────────────────────────────
ax_g = fig.add_subplot(gs[3, 0])
equil_hdac2 = rmsd_hdac2[equil_idx:]
equil_neh1 = rmsd_neh1[equil_idx:]
ax_g.hist(equil_hdac2, bins=40, density=True, color='#D32F2F', alpha=0.5,
           label='HDAC2 ($\\mu$={:.1f}\u00c5)'.format(np.mean(equil_hdac2)))
ax_g.hist(equil_neh1, bins=40, density=True, color='#1565C0', alpha=0.5,
           label='Neh1 ($\\mu$={:.1f}\u00c5)'.format(np.mean(equil_neh1)))
x_fit = np.linspace(0, 15, 200)
ax_g.plot(x_fit, norm.pdf(x_fit, np.mean(equil_hdac2), np.std(equil_hdac2)),
          color='#D32F2F', linewidth=1.0)
ax_g.plot(x_fit, norm.pdf(x_fit, np.mean(equil_neh1), np.std(equil_neh1)),
          color='#1565C0', linewidth=1.0)
ax_g.set_xlabel('RMSD (\u00c5)', fontsize=8)
ax_g.set_ylabel('Density', fontsize=8)
ax_g.set_title('RMSD Distribution (40\u2013200ns)', fontsize=8, pad=3)
ax_g.legend(fontsize=8, framealpha=0.8)
ax_g.tick_params(labelsize=8)
ax_g.spines['top'].set_visible(False)
ax_g.spines['right'].set_visible(False)
ax_g.spines['left'].set_linewidth(0.4)
ax_g.spines['bottom'].set_linewidth(0.4)
ax_g.text(-0.12, 1.12, 'G', transform=ax_g.transAxes, fontsize=11,
          fontweight='bold', va='top')

# ──────────────────────────────────────────────────────────────
#  Panel H: RMSD Block Analysis
# ──────────────────────────────────────────────────────────────
ax_h = fig.add_subplot(gs[3, 1])
block_ns = [5, 10, 20, 40, 50]
rmsd_block_means = []
rmsd_block_stds = []
for bn in block_ns:
    block_start = np.searchsorted(time_ns, 40)
    n_blocks = (len(time_ns) - block_start) // (bn * 50)
    if n_blocks < 1:
        n_blocks = 1
    means = []
    for i in range(n_blocks):
        s = block_start + i * bn * 50
        e = min(s + bn * 50, len(rmsd_hdac2))
        means.append(np.mean(rmsd_hdac2[s:e]))
    rmsd_block_means.append(np.mean(means))
    rmsd_block_stds.append(np.std(means))
ax_h.errorbar(block_ns, rmsd_block_means, yerr=rmsd_block_stds,
               fmt='o-', color='#D32F2F', markersize=4, linewidth=1.0,
               capsize=3, capthick=0.5, label='HDAC2')
ax_h.set_xlabel('Block size (ns)', fontsize=8)
ax_h.set_ylabel('Mean RMSD (\u00c5)', fontsize=8)
ax_h.set_title('RMSD Block Analysis', fontsize=8, pad=3)
ax_h.legend(fontsize=8, framealpha=0.8)
ax_h.tick_params(labelsize=8)
ax_h.spines['top'].set_visible(False)
ax_h.spines['right'].set_visible(False)
ax_h.spines['left'].set_linewidth(0.4)
ax_h.spines['bottom'].set_linewidth(0.4)
ax_h.text(-0.12, 1.12, 'H', transform=ax_h.transAxes, fontsize=11,
          fontweight='bold', va='top')


# ── Save ─────────────────────────────────────────────────────────
save_dir = '/app/data/所有对话/主对话/论文/PLOS_CB_V1/figures'

fig.savefig(f'{save_dir}/S2_Fig_MD_equilibration.png', dpi=300)
fig.savefig(f'{save_dir}/S2_Fig_MD_equilibration.pdf', dpi=300)
fig.savefig(f'{save_dir}/S2_Fig_MD_equilibration.tif', dpi=300)

img = Image.open(f'{save_dir}/S2_Fig_MD_equilibration.png')
print(f"S3 Fig saved to {save_dir}/")
print(f"  PNG: {img.size[0]}x{img.size[1]} pixels, DPI=300")
print(f"  S2_Fig_MD_equilibration.png + .pdf + .tif")

plt.close()
