from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "figures" / "supplementary"
OUTPUT.mkdir(parents=True, exist_ok=True)

patient = pd.read_csv(ROOT / "tables" / "supplementary" / "spatial_gain_patient_data.tsv", sep="\t")
robustness = pd.read_csv(ROOT / "tables" / "supplementary" / "spatial_gain_robustness.tsv", sep="\t")
external = patient[(patient["cohort"] != "sonpatki") & patient["mes_spatial_organization_k8"].notna()].copy()

WIDTH = 3600
HEIGHT = 1900
INK = "#151719"
BLUE = "#1664A8"
GREY = "#6B7280"
LIGHT = "#D8DDE3"
PALE = "#EAF2F8"
WHITE = "#FFFFFF"
FONT = "C:/Windows/Fonts/arial.ttf"
BOLD = "C:/Windows/Fonts/arialbd.ttf"

image = Image.new("RGB", (WIDTH, HEIGHT), WHITE)
draw = ImageDraw.Draw(image)


def font(size, bold=False):
    return ImageFont.truetype(BOLD if bold else FONT, size)


def label(x, y, value, size, colour=INK, bold=False, anchor="la"):
    draw.text((x, y), value, font=font(size, bold), fill=colour, anchor=anchor)


label(170, 110, "Spatial organization predicts when geometry helps", 72, INK, True)
label(170, 210, "External patients only  |  binary MES-domain organization  |  no held-out labels enter the model", 35, GREY)

left = (230, 430, 2050, 1580)
right = (2310, 430, 3430, 1580)

for box in [left, right]:
    draw.rounded_rectangle(box, radius=24, fill=WHITE, outline=LIGHT, width=4)

label(left[0] + 70, left[1] + 55, "A", 48, BLUE, True)
label(left[0] + 145, left[1] + 55, "Patient-level external validation", 44, INK, True)
label(left[0] + 145, left[1] + 120, "Stronger spatial domains were linked to larger log-loss gains", 29, GREY)

plot = (left[0] + 150, left[1] + 235, left[2] - 100, left[3] - 145)
x_min, x_max = 0.0, 0.66
y_min, y_max = 0.0, 0.40


def xmap(value):
    return plot[0] + (value - x_min) / (x_max - x_min) * (plot[2] - plot[0])


def ymap(value):
    return plot[3] - (value - y_min) / (y_max - y_min) * (plot[3] - plot[1])


for value in np.arange(0, 0.61, 0.1):
    x = xmap(value)
    draw.line((x, plot[1], x, plot[3]), fill=PALE, width=3)
    label(x, plot[3] + 35, f"{value:.1f}", 28, GREY, anchor="ma")
for value in np.arange(0, 0.41, 0.1):
    y = ymap(value)
    draw.line((plot[0], y, plot[2], y), fill=PALE, width=3)
    label(plot[0] - 30, y, f"{value:.1f}", 28, GREY, anchor="rm")
draw.line((plot[0], plot[3], plot[2], plot[3]), fill=INK, width=4)
draw.line((plot[0], plot[1], plot[0], plot[3]), fill=INK, width=4)

x_values = external["mes_spatial_organization_k8"].to_numpy(dtype=float)
y_values = external["log_loss_gain"].to_numpy(dtype=float)
slopes = [(y_values[j] - y_values[i]) / (x_values[j] - x_values[i]) for i in range(len(x_values)) for j in range(i + 1, len(x_values)) if x_values[j] != x_values[i]]
slope = float(np.median(slopes))
intercept = float(np.median(y_values - slope * x_values))
line_start = max(x_min, min(x_values) - 0.02)
line_stop = min(x_max, max(x_values) + 0.02)
if slope > 0:
    line_start = max(line_start, (y_min - intercept) / slope)
    line_stop = min(line_stop, (y_max - intercept) / slope)
draw.line((xmap(line_start), ymap(intercept + slope * line_start), xmap(line_stop), ymap(intercept + slope * line_stop)), fill=BLUE, width=8)

offsets = {
    "MGH258": (20, -45),
    "ZH881": (20, -45),
    "ZH916": (-20, -55),
    "ZH1007": (-15, 38),
    "ZH1019": (25, 20),
    "GBM_3": (20, -62),
    "GBM_5": (20, -42),
}
for _, row in external.iterrows():
    x = xmap(row["mes_spatial_organization_k8"])
    y = ymap(row["log_loss_gain"])
    if row["cohort"] == "greenwald":
        draw.ellipse((x - 16, y - 16, x + 16, y + 16), fill=BLUE, outline=INK, width=3)
    else:
        draw.rectangle((x - 15, y - 15, x + 15, y + 15), fill=WHITE, outline=BLUE, width=6)
    dx, dy = offsets.get(row["patient_id"], (20, -40))
    label(x + dx, y + dy, row["patient_id"], 26, INK, True)

label((plot[0] + plot[2]) / 2, left[3] - 70, "MES spatial organization  (Moran ratio, k = 8)", 31, INK, True, "ma")
label(plot[0], plot[1] - 40, "Log-loss gain", 31, INK, True, "la")
label(left[2] - 90, left[1] + 205, "ρ = 0.893  |  permutation P = 0.0118", 31, BLUE, True, "ra")

label(right[0] + 60, right[1] + 55, "B", 48, BLUE, True)
label(right[0] + 135, right[1] + 55, "Robustness", 44, INK, True)
label(right[0] + 135, right[1] + 120, "Association across scales and error metrics", 29, GREY)

bar_plot = (right[0] + 300, right[1] + 245, right[2] - 90, right[3] - 130)
for value in np.arange(0, 1.01, 0.2):
    x = bar_plot[0] + value * (bar_plot[2] - bar_plot[0])
    draw.line((x, bar_plot[1], x, bar_plot[3]), fill=PALE, width=3)
    label(x, bar_plot[3] + 35, f"{value:.1f}", 27, GREY, anchor="ma")

ordered = robustness.sort_values(["k", "gain_metric"]).reset_index(drop=True)
row_gap = (bar_plot[3] - bar_plot[1]) / len(ordered)
for index, row in ordered.iterrows():
    y = bar_plot[1] + row_gap * (index + 0.5)
    x0 = bar_plot[0]
    x1 = bar_plot[0] + row["spearman_rho"] * (bar_plot[2] - bar_plot[0])
    draw.line((x0, y, x1, y), fill=LIGHT, width=10)
    if row["gain_metric"] == "log_loss_gain":
        draw.ellipse((x1 - 15, y - 15, x1 + 15, y + 15), fill=BLUE, outline=INK, width=3)
        metric = "Log loss"
    else:
        draw.rectangle((x1 - 14, y - 14, x1 + 14, y + 14), fill=WHITE, outline=BLUE, width=6)
        metric = "Brier"
    label(bar_plot[0] - 30, y, f"k = {int(row['k'])}   {metric}", 29, INK, True, "rm")
    label(x1 + 28, y, f"{row['spearman_rho']:.2f}", 27, BLUE, True, "lm")

label((bar_plot[0] + bar_plot[2]) / 2, right[3] - 58, "Spearman ρ", 31, INK, True, "ma")
label(right[0] + 70, right[3] - 120, "All six BH-adjusted q ≤ 0.0366", 30, BLUE, True)

label(170, 1740, "Circles: Greenwald cohort   Squares: Ren cohort   Trend line: Theil-Sen guide", 29, GREY)
label(3430, 1740, "Exploratory patient-level analysis", 29, GREY, False, "ra")

base = OUTPUT / "figure_spatial_gain_mechanism"
image.save(base.with_suffix(".png"), dpi=(300, 300))
image.save(base.with_suffix(".tiff"), compression="tiff_lzw", dpi=(300, 300))
image.save(base.with_suffix(".pdf"), resolution=300)
