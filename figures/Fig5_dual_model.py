#!/usr/bin/env python3
"""Fig 5: Catalytic Incompatibility of HDAC2–NRF2.

Optimized layout with precise geometric calculations:
- Arm1 and Arm2 labels aligned at same y-level
- Top elements (nucleosome and HDAC2/NRF2) aligned
- Bottom elements (deacetylated nucleosome and energy box) aligned
- HDAC2 ellipse and NRF2 box tangent (not overlapping)
- All markers and text properly contained within shapes
- Solid lines for Arm1 (experimental), dashed for computational evidence
- Professional academic color scheme

Output: 2250px wide (7.5" × 300 DPI), PNG + PDF + TIFF.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle, FancyArrowPatch
from PIL import Image
import os
import math

plt.rcParams.update({
    'font.family': 'Liberation Sans', 'font.size': 9,
    'axes.linewidth': 0.6, 'axes.labelsize': 9,
    'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'legend.fontsize': 8, 'figure.dpi': 300, 'savefig.dpi': 300,
    'savefig.bbox': 'standard', 'savefig.pad_inches': 0.02,
})

# Professional academic color palette
BLACK = '#1a1a1a'
DARK_GRAY = '#424242'
GRAY = '#757575'
LIGHT_GRAY = '#9E9E9E'
ARM1_GREEN = '#2E7D32'      # Epigenetic repression
ARM1_GREEN_LIGHT = '#66BB6A'
ARM2_RED = '#C62828'         # Non-catalytic interaction
ARM2_RED_LIGHT = '#EF5350'
ACCENT_BLUE = '#1565C0'      # NRF2
ACCENT_BLUE_LIGHT = '#42A5F5'
PURPLE = '#6A1B9A'           # Zn²⁺
DIVIDER_GRAY = '#BDBDBD'

# ══════════════════════════════════════════════════════════════════
#  GEOMETRIC PARAMETERS (precisely calculated for alignment)
# ══════════════════════════════════════════════════════════════════

# --- Canvas ---
FIG_W = 7.5            # inches
X_MIN = 0.3
X_MAX = 14.9
Y_MIN = 0.5
Y_MAX = 9.5
FIG_H = FIG_W / ((X_MAX - X_MIN) / (Y_MAX - Y_MIN))

# --- Alignment Y-levels ---
ARM_LABEL_Y = 9.0          # Arm1 and Arm2 labels
TOP_ELEMENT_Y = 7.5        # Nucleosome and HDAC2/NRF2 complex
MIDDLE_ELEMENT_Y = 5.5     # HDAC2 (Arm1)
LOWER_ELEMENT_Y = 3.8      # Promoter (Arm1)
BOTTOM_ELEMENT_Y = 2.0     # Deacetylated nucleosome (Arm1)
ENERGY_BOX_CENTER_Y = 2.65 # Energy box center (Arm2)
BOTTOM_ALIGN_Y = 1.3       # Bottom alignment line

# --- X-centers ---
ARM1_CX = 3.0              # Arm1 center
ARM2_CX = 10.6             # Arm2 center (HDAC2 + NRF2)
HDAC2_R_CX = 9.5           # Right HDAC2 center
NRF2_CX = 11.7             # NRF2 center
TANGENT_X = 10.7           # Tangent point between HDAC2 and NRF2
DIVIDER_X = 7.0            # Center divider

# ══════════════════════════════════════════════════════════════════
#  LEFT ARM (Arm1: Epigenetic Repression)
# ══════════════════════════════════════════════════════════════════

# Nucleosome (acetylated)
NUC_CX = ARM1_CX
NUC_CY = TOP_ELEMENT_Y
NUC_R = 0.80

# HDAC2 enzyme (left)
HDAC2_L_CX = ARM1_CX
HDAC2_L_CY = MIDDLE_ELEMENT_Y
HDAC2_L_W = 2.4            # width (x-diameter)
HDAC2_L_H = 1.4            # height (y-diameter)

# NFE2L2 Promoter
PROMO_CX = ARM1_CX
PROMO_CY = LOWER_ELEMENT_Y
PROMO_W = 1.6
PROMO_H = 1.2
PROMO_RX = PROMO_CX - PROMO_W / 2
PROMO_RY = PROMO_CY - PROMO_H / 2

# Deacetylated nucleosome
NUC2_CX = ARM1_CX
NUC2_CY = BOTTOM_ELEMENT_Y
NUC2_R = 0.70

# ══════════════════════════════════════════════════════════════════
#  RIGHT ARM (Arm2: Non-catalytic Interaction)
# ══════════════════════════════════════════════════════════════════

# HDAC2 enzyme (right)
HDAC2_R_CY = TOP_ELEMENT_Y
HDAC2_R_W = 2.4            # width
HDAC2_R_H = 1.4            # height

# NRF2 Neh1 domain
NRF2_CY = TOP_ELEMENT_Y
NRF2_W = 2.0
NRF2_H = 2.2
NRF2_RX = NRF2_CX - NRF2_W / 2
NRF2_RY = NRF2_CY - NRF2_H / 2

# Residues (H179 and K506)
RESIDUE_Y = TOP_ELEMENT_Y
H179_CX = HDAC2_R_CX + 0.9    # Inside HDAC2 ellipse, near right edge
K506_CX = NRF2_RX + 0.3       # Inside NRF2 box, near left edge

# Binding interface (dashed box at tangent point)
BIND_BOX_CX = TANGENT_X
BIND_BOX_CY = TOP_ELEMENT_Y
BIND_BOX_W = 1.2
BIND_BOX_H = 1.4
BIND_BOX_RX = BIND_BOX_CX - BIND_BOX_W / 2
BIND_BOX_RY = BIND_BOX_CY - BIND_BOX_H / 2

# Energy barrier box
ENERGY_BOX_W = 3.8
ENERGY_BOX_H = 2.7
ENERGY_BOX_RX = ARM2_CX - ENERGY_BOX_W / 2
ENERGY_BOX_RY = ENERGY_BOX_CENTER_Y - ENERGY_BOX_H / 2

# ══════════════════════════════════════════════════════════════════
#  HELPER: arrow endpoint on ellipse/circle/rectangle edge
# ══════════════════════════════════════════════════════════════════

def point_on_circle(cx, cy, r, tx, ty):
    """Return point on circle edge along direction from center to (tx,ty)."""
    dx = tx - cx
    dy = ty - cy
    dist = math.hypot(dx, dy)
    if dist == 0:
        return cx, cy + r
    return cx + r * dx / dist, cy + r * dy / dist


def point_on_ellipse(cx, cy, w, h, tx, ty):
    """Return point on ellipse edge along direction from center to (tx,ty).
    w = full width (x-diameter), h = full height (y-diameter).
    """
    a = w / 2.0
    b = h / 2.0
    dx = tx - cx
    dy = ty - cy
    dist = math.hypot(dx, dy)
    if dist == 0:
        return cx, cy + b
    # Parameter t where ray intersects ellipse: (dx*t/a)^2 + (dy*t/b)^2 = 1
    denom = math.sqrt((dx / a) ** 2 + (dy / b) ** 2)
    t = 1.0 / denom
    return cx + dx * t, cy + dy * t


def point_on_rect(rx, ry, rw, rh, tx, ty):
    """Return point on rectangle edge along direction from rect center to (tx,ty).
    rx,ry = bottom-left corner; rw,rh = width,height.
    """
    cx = rx + rw / 2.0
    cy = ry + rh / 2.0
    dx = tx - cx
    dy = ty - cy
    if dx == 0 and dy == 0:
        return cx, cy
    # Find smallest t such that center + t*(dx,dy) hits edge
    t_x = (rw / 2.0) / abs(dx) if dx != 0 else float('inf')
    t_y = (rh / 2.0) / abs(dy) if dy != 0 else float('inf')
    t = min(t_x, t_y)
    return cx + dx * t, cy + dy * t


# ══════════════════════════════════════════════════════════════════
#  FIGURE
# ══════════════════════════════════════════════════════════════════

fig, ax = plt.subplots(1, 1, figsize=(FIG_W, FIG_H))
ax.set_xlim(X_MIN, X_MAX)
ax.set_ylim(Y_MIN, Y_MAX)
ax.set_aspect('equal')
ax.axis('off')

# ── Title ──
TITLE_Y = Y_MAX - 0.15
ax.text((X_MIN + X_MAX) / 2, TITLE_Y,
        'Catalytic Incompatibility of HDAC2\u2013NRF2',
        fontsize=11, ha='center', va='top', fontweight='bold', color=BLACK)

# ── Arm labels (aligned at same y-level) ──
ax.text(ARM1_CX, ARM_LABEL_Y,
        'Arm 1: Epigenetic Repression',
        fontsize=9, ha='center', fontweight='bold', color=ARM1_GREEN)
ax.text(ARM2_CX, ARM_LABEL_Y,
        'Arm 2: Non-catalytic Interaction',
        fontsize=9, ha='center', fontweight='bold', color=ARM2_RED)

# ── Center divider ──
ax.plot([DIVIDER_X, DIVIDER_X], [Y_MIN + 0.3, Y_MAX - 0.8],
        color=DIVIDER_GRAY, linestyle='--', linewidth=0.6, alpha=0.5)

# ══════════════════════════════════════════════════════════════════
#  LEFT ARM (Arm1: Epigenetic Repression - SOLID LINES)
# ══════════════════════════════════════════════════════════════════

# --- Acetylated nucleosome ---
nuc = Circle((NUC_CX, NUC_CY), NUC_R, facecolor='white', edgecolor=BLACK, linewidth=0.8)
ax.add_patch(nuc)
ax.text(NUC_CX, NUC_CY, 'DNA', fontsize=9, ha='center', va='center',
        fontweight='bold', color=BLACK)

# Acetyl groups (offset to avoid overlap with dots)
for side in [-1, 1]:
    # Tail attachment point on nucleosome
    tail_start_x = NUC_CX + side * (NUC_R * 0.70)
    tail_start_y = NUC_CY - NUC_R * 0.50
    
    # Tail end point
    tail_end_x = tail_start_x + side * 0.35
    tail_end_y = tail_start_y - 0.50
    
    # Draw tail line
    ax.plot([tail_start_x, tail_end_x], [tail_start_y, tail_end_y],
            color=ARM1_GREEN, linewidth=1.2)
    
    # Draw acetyl group dot
    ax.plot(tail_end_x, tail_end_y, 'o', color=ARM1_GREEN, markersize=4)
    
    # Add "Ac" label (offset to side to avoid overlap)
    ax.text(tail_end_x + side * 0.18, tail_end_y - 0.10, 'Ac', fontsize=7,
            color=ARM1_GREEN, fontweight='bold', ha='center', va='center')

# --- Arrow: nucleosome → HDAC2 (vertical, downward) ---
s = point_on_circle(NUC_CX, NUC_CY, NUC_R, HDAC2_L_CX, HDAC2_L_CY)
e = point_on_ellipse(HDAC2_L_CX, HDAC2_L_CY, HDAC2_L_W, HDAC2_L_H, NUC_CX, NUC_CY)
ax.annotate('', xy=e, xytext=s,
            arrowprops=dict(arrowstyle='->', color=BLACK, lw=0.9, linestyle='-'))

# --- HDAC2 enzyme (left) ---
hdac2_left = Ellipse((HDAC2_L_CX, HDAC2_L_CY), HDAC2_L_W, HDAC2_L_H,
                      facecolor='white', edgecolor=BLACK, linewidth=0.8)
ax.add_patch(hdac2_left)
ax.text(HDAC2_L_CX, HDAC2_L_CY + 0.08, 'HDAC2', fontsize=9, ha='center', va='center',
        fontweight='bold', color=BLACK)

# Catalytic site marker (inside ellipse)
cat_x = HDAC2_L_CX - HDAC2_L_W * 0.30
cat_y = HDAC2_L_CY - HDAC2_L_H * 0.25
ax.plot(cat_x, cat_y, 'o', color=ARM1_GREEN, markersize=5)
ax.text(cat_x, cat_y - 0.20, 'cat.', fontsize=7, ha='center', va='center',
        color=ARM1_GREEN, fontstyle='italic')

# --- Arrow: HDAC2 → promoter (horizontal, rightward) ---
s = point_on_ellipse(HDAC2_L_CX, HDAC2_L_CY, HDAC2_L_W, HDAC2_L_H, PROMO_CX, PROMO_CY)
e = point_on_rect(PROMO_RX, PROMO_RY, PROMO_W, PROMO_H, HDAC2_L_CX, HDAC2_L_CY)
ax.annotate('', xy=e, xytext=s,
            arrowprops=dict(arrowstyle='->', color=BLACK, lw=0.9, linestyle='-'))

# --- NFE2L2 promoter ---
promoter = Rectangle((PROMO_RX, PROMO_RY), PROMO_W, PROMO_H,
                      facecolor='white', edgecolor=ACCENT_BLUE, linewidth=0.8)
ax.add_patch(promoter)
ax.text(PROMO_CX, PROMO_RY + PROMO_H * 0.65, 'NFE2L2', fontsize=8,
        ha='center', va='center', fontweight='bold', color=ACCENT_BLUE)
ax.text(PROMO_CX, PROMO_RY + PROMO_H * 0.35, 'Promoter', fontsize=7,
        ha='center', va='center', color=ACCENT_BLUE)

# --- Arrow: promoter → transcription repression (downward) ---
trans_label_y = PROMO_RY - 0.15
e_rect = point_on_rect(PROMO_RX, PROMO_RY, PROMO_W, PROMO_H, PROMO_CX, trans_label_y)
ax.annotate('', xy=(PROMO_CX, trans_label_y - 0.05), xytext=e_rect,
            arrowprops=dict(arrowstyle='->', color=ARM2_RED, lw=1.0, linestyle='-'))
ax.text(PROMO_CX, trans_label_y - 0.25, '\u2193 NRF2 transcription',
        fontsize=8.5, ha='center', va='top', fontweight='bold', color=ARM2_RED)

# --- Deacetylated nucleosome ---
nuc2 = Circle((NUC2_CX, NUC2_CY), NUC2_R, facecolor='white', edgecolor=GRAY, linewidth=0.8)
ax.add_patch(nuc2)
ax.text(NUC2_CX, NUC2_CY, 'DNA', fontsize=8, ha='center', va='center',
        fontweight='bold', color=GRAY)

# Tails (no Ac)
for side in [-1, 1]:
    tail_start_x = NUC2_CX + side * (NUC2_R * 0.65)
    tail_start_y = NUC2_CY - NUC2_R * 0.50
    tail_end_x = tail_start_x + side * 0.28
    tail_end_y = tail_start_y - 0.40
    ax.plot([tail_start_x, tail_end_x], [tail_start_y, tail_end_y],
            color=GRAY, linewidth=0.8)

ax.text(NUC2_CX, NUC2_CY - NUC2_R - 0.22, 'Deacetylated',
        fontsize=7, ha='center', color=GRAY, fontstyle='italic')

# --- Arrow: HDAC2 → deacetylated nucleosome (vertical, downward) ---
s = point_on_ellipse(HDAC2_L_CX, HDAC2_L_CY, HDAC2_L_W, HDAC2_L_H, NUC2_CX, NUC2_CY)
e = point_on_circle(NUC2_CX, NUC2_CY, NUC2_R, HDAC2_L_CX, HDAC2_L_CY)
ax.annotate('', xy=e, xytext=s,
            arrowprops=dict(arrowstyle='->', color=GRAY, lw=0.8, linestyle='-'))

# ══════════════════════════════════════════════════════════════════
#  RIGHT ARM (Arm2: Non-catalytic Interaction - DASHED for computational)
# ══════════════════════════════════════════════════════════════════

# --- HDAC2 protein (right) ---
hdac2_right = Ellipse((HDAC2_R_CX, HDAC2_R_CY), HDAC2_R_W, HDAC2_R_H,
                       facecolor='white', edgecolor=BLACK, linewidth=0.8)
ax.add_patch(hdac2_right)
ax.text(HDAC2_R_CX, HDAC2_R_CY + HDAC2_R_H * 0.28, 'HDAC2',
        fontsize=10, ha='center', va='center', fontweight='bold', color=BLACK)

# H179 residue (inside HDAC2 ellipse)
ax.plot(H179_CX, RESIDUE_Y, 'o', color=ARM2_RED, markersize=8)
ax.text(H179_CX, RESIDUE_Y - 0.38, 'H179', fontsize=8,
        ha='center', fontweight='bold', color=ARM2_RED)

# Zn2+ (inside HDAC2 ellipse)
zn_x = HDAC2_R_CX - HDAC2_R_W * 0.10
zn_y = HDAC2_R_CY - HDAC2_R_H * 0.22
ax.plot(zn_x, zn_y, 'D', color=PURPLE, markersize=5)
ax.text(zn_x, zn_y - 0.26, 'Zn$^{2+}$', fontsize=7,
        ha='center', color=PURPLE, fontweight='bold')

# --- NRF2 Neh1 ---
nrf2 = Rectangle((NRF2_RX, NRF2_RY), NRF2_W, NRF2_H,
                  facecolor='white', edgecolor=BLACK, linewidth=0.8)
ax.add_patch(nrf2)
ax.text(NRF2_CX, NRF2_CY + NRF2_H * 0.28, 'NRF2',
        fontsize=10, ha='center', va='center', fontweight='bold', color=ACCENT_BLUE)
ax.text(NRF2_CX, NRF2_CY + NRF2_H * 0.05, 'Neh1',
        fontsize=8, ha='center', va='center', color=GRAY, fontstyle='italic')

# K506 (acetylated lysine, inside NRF2 box)
ax.plot(K506_CX, RESIDUE_Y, 'o', color=ACCENT_BLUE, markersize=8)
ax.text(K506_CX, RESIDUE_Y - 0.38, 'K506', fontsize=8,
        ha='center', fontweight='bold', color=ACCENT_BLUE)
ax.text(K506_CX, RESIDUE_Y - 0.72, '(Ac)', fontsize=7,
        ha='center', color=ACCENT_BLUE, fontstyle='italic')

# --- Distance line between H179 and K506 (DASHED - computational) ---
ax.plot([H179_CX, K506_CX], [RESIDUE_Y, RESIDUE_Y],
        color=BLACK, linestyle='--', linewidth=0.8)
dist_mid_x = (H179_CX + K506_CX) / 2
ax.text(dist_mid_x, RESIDUE_Y + 0.22, '11.11 \u00c5',
        fontsize=9, ha='center', fontweight='bold', color=BLACK,
        bbox=dict(boxstyle='square,pad=0.06', facecolor='white',
                  edgecolor=GRAY, linewidth=0.4))

# --- Binding interface (dashed rectangle at tangent point) ---
bind_rect = Rectangle((BIND_BOX_RX, BIND_BOX_RY), BIND_BOX_W, BIND_BOX_H,
                       facecolor='none', edgecolor=GRAY,
                       linewidth=0.7, linestyle=':')
ax.add_patch(bind_rect)

# --- Arrow: binding interface → energy box (DASHED - computational) ---
arrow_start_y = BIND_BOX_RY
arrow_end_y = ENERGY_BOX_RY + ENERGY_BOX_H
ax.annotate('', xy=(ARM2_CX, arrow_end_y),
            xytext=(ARM2_CX, arrow_start_y),
            arrowprops=dict(arrowstyle='->', color=GRAY, lw=0.9, linestyle='--'))

# --- Energy barrier box ---
energy_box = Rectangle((ENERGY_BOX_RX, ENERGY_BOX_RY), ENERGY_BOX_W, ENERGY_BOX_H,
                        facecolor='white', edgecolor=BLACK, linewidth=0.7)
ax.add_patch(energy_box)

# Energy box content
energy_top_y = ENERGY_BOX_RY + ENERGY_BOX_H
ax.text(ARM2_CX, energy_top_y - 0.35, 'Energy Barrier at 5 \u00c5',
        fontsize=9, ha='center', fontweight='bold', color=BLACK)
ax.text(ARM2_CX, energy_top_y - 0.80,
        '$\\Delta G^{\\ddagger}$ = 9.59 kcal/mol',
        fontsize=9, ha='center', fontweight='bold', color=ARM2_RED)
ax.text(ARM2_CX, energy_top_y - 1.20,
        '95% CI: 7.2\u201312.8 kcal/mol',
        fontsize=8, ha='center', color=GRAY)
ax.text(ARM2_CX, energy_top_y - 1.60,
        'P = 1.03$\\times$10$^{-7}$ (Boltzmann)',
        fontsize=8, ha='center', fontweight='bold', color=PURPLE)

# ══════════════════════════════════════════════════════════════════
#  SAVE
# ══════════════════════════════════════════════════════════════════
save_dir = '/app/data/所有对话/主对话/论文/PLOS_CB_V1/figures'
os.makedirs(save_dir, exist_ok=True)
fig.savefig(f'{save_dir}/Fig5_dual_model.png', dpi=300)
fig.savefig(f'{save_dir}/Fig5_dual_model.pdf', dpi=300)
fig.savefig(f'{save_dir}/Fig5_dual_model.tif', dpi=300)

img = Image.open(f'{save_dir}/Fig5_dual_model.png')
print(f"Fig5: {img.size[0]}x{img.size[1]} px, DPI=300")
plt.close()
