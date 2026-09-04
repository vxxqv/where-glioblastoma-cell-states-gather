from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "figures" / "main"
OUTPUT.mkdir(parents=True, exist_ok=True)
patient = pd.read_csv(ROOT / "tables" / "supplementary" / "compositional_graph_patient_metrics.tsv", sep="\t")
external = pd.read_csv(ROOT / "tables" / "supplementary" / "compositional_graph_external_patient_metrics.tsv", sep="\t")
null = pd.read_csv(ROOT / "tables" / "supplementary" / "compositional_graph_geometry_null.tsv", sep="\t")
inference = pd.read_csv(ROOT / "tables" / "main" / "compositional_graph_patient_inference.tsv", sep="\t")

WIDTH = 4200
HEIGHT = 3500
INK = "#17212B"
BLUE = "#1769AA"
GREY = "#A7B0B8"
LIGHT = "#E9EEF2"
WHITE = "#FFFFFF"
FONT = "C:/Windows/Fonts/arial.ttf"
BOLD = "C:/Windows/Fonts/arialbd.ttf"
image = Image.new("RGB", (WIDTH, HEIGHT), WHITE)
draw = ImageDraw.Draw(image)


def font(size, bold=False):
    return ImageFont.truetype(BOLD if bold else FONT, size)


def centered(box, value, size, colour=INK, bold=False, spacing=7):
    left, top, right, bottom = box
    lines = value.split("\n")
    heights = [draw.textbbox((0, 0), line, font=font(size, bold))[3] for line in lines]
    y = top + (bottom - top - sum(heights) - spacing * (len(lines) - 1)) / 2
    for line, height in zip(lines, heights):
        bounds = draw.textbbox((0, 0), line, font=font(size, bold))
        x = left + (right - left - bounds[2] + bounds[0]) / 2
        draw.text((x, y), line, font=font(size, bold), fill=colour)
        y += height + spacing


def arrow(x1, y1, x2, y2):
    draw.line((x1, y1, x2, y2), fill=BLUE, width=8)
    draw.polygon([(x2, y2), (x2 - 30, y2 - 18), (x2 - 30, y2 + 18)], fill=BLUE)


def panel(x, y, label, title):
    draw.text((x, y), label, font=font(58, True), fill=INK)
    draw.text((x + 82, y + 5), title, font=font(46, True), fill=INK)


draw.text((165, 70), "Tissue geometry improves prediction of the full glioblastoma state mixture", font=font(64, True), fill=INK)
draw.text((168, 158), "Nested patient-held-out evaluation and frozen external transfer", font=font(35), fill="#53616D")
panel(170, 270, "A", "Inductive simplex workflow")
boxes = [(230, 465, 960, 790, "Six local\nprogrammes"), (1190, 465, 2020, 790, "Patient-balanced\nlog-ratio model"), (2250, 465, 3010, 790, "Held-out\ncoordinate graph"), (3240, 465, 3970, 790, "NPC  OPC\nAC  MES")]
for index, (left, top, right, bottom, label) in enumerate(boxes):
    draw.rounded_rectangle((left, top, right, bottom), radius=28, outline=BLUE if index else INK, width=7, fill=WHITE)
    centered((left, top, right, bottom), label, 41, bold=index in [1, 3])
for first, second in zip(boxes[:-1], boxes[1:]):
    arrow(first[2] + 30, 630, second[0] - 30, 630)
nodes = [(2435, 570), (2640, 525), (2795, 675), (2500, 710)]
for first, second in [(0, 1), (0, 3), (1, 2), (2, 3)]:
    draw.line((nodes[first][0], nodes[first][1], nodes[second][0], nodes[second][1]), fill=GREY, width=4)
for x, y in nodes:
    draw.ellipse((x - 17, y - 17, x + 17, y + 17), fill=BLUE)
draw.text((635, 860), "nested selection inside training patients", font=font(32, True), fill=INK)
draw.text((2355, 860), "coordinates only, no held-out state labels", font=font(32, True), fill=BLUE)
draw.line((150, 985, 4050, 985), fill=LIGHT, width=4)


def paired_plot(box, frame, labels, title, external_plot=False):
    left, top, right, bottom = box
    draw.text((left, top - 80), title, font=font(37, True), fill=INK)
    maximum = max(frame["local_soft_cross_entropy"].max(), frame["spatial_soft_cross_entropy"].max()) * 1.05
    minimum = min(frame["local_soft_cross_entropy"].min(), frame["spatial_soft_cross_entropy"].min()) * .92
    draw.line((left, bottom, right, bottom), fill=INK, width=5)
    rows = list(frame.itertuples())
    spacing = (bottom - top) / max(1, len(rows) - 1)
    for index, row in enumerate(rows):
        y = top + index * spacing
        x_local = left + (row.local_soft_cross_entropy - minimum) / (maximum - minimum) * (right - left)
        x_spatial = left + (row.spatial_soft_cross_entropy - minimum) / (maximum - minimum) * (right - left)
        draw.line((x_local, y, x_spatial, y), fill=GREY, width=5)
        draw.ellipse((x_local - 15, y - 15, x_local + 15, y + 15), fill=WHITE, outline=INK, width=4)
        draw.ellipse((x_spatial - 17, y - 17, x_spatial + 17, y + 17), fill=BLUE, outline=BLUE)
        draw.text((left - 300 if external_plot else left - 180, y - 18), labels[index], font=font(25), fill=INK)
    for tick in np.linspace(minimum, maximum, 4):
        x = left + (tick - minimum) / (maximum - minimum) * (right - left)
        draw.line((x, bottom, x, bottom + 12), fill=INK, width=4)
        centered((x - 100, bottom + 15, x + 100, bottom + 75), f"{tick:.2f}", 26)
    centered((left, bottom + 70, right, bottom + 150), "Soft cross-entropy  lower is better", 29, bold=True)


panel(170, 1070, "B", "Every discovery patient improved")
patient = patient.sort_values("local_soft_cross_entropy")
paired_plot((500, 1295, 1940, 3050), patient, patient["patient_id"].tolist(), "13 nested outer folds")
draw.rectangle((750, 3195, 790, 3235), fill=WHITE, outline=INK, width=4)
draw.text((810, 3192), "Local", font=font(29), fill=INK)
draw.ellipse((1120, 3195, 1160, 3235), fill=BLUE)
draw.text((1180, 3192), "Spatial", font=font(29), fill=INK)

panel(2220, 1070, "C", "Frozen improvement in all external patients")
external = external.sort_values(["cohort", "local_soft_cross_entropy"])
external_labels = [f"{row.cohort.title()}  {row.patient_id}" for row in external.itertuples()]
paired_plot((2630, 1330, 3990, 2250), external, external_labels, "Five Greenwald and three Ren patients", True)

panel(2220, 2470, "D", "Correct geometry beats the null")
plot = (2340, 2695, 3990, 3280)
values = null["null_soft_cross_entropy_gain"].to_numpy()
counts, edges = np.histogram(values, bins=24)
lower = min(values.min(), -.016)
upper = .023
draw.line((plot[0], plot[3], plot[2], plot[3]), fill=INK, width=5)
for count, first, second in zip(counts, edges[:-1], edges[1:]):
    x1 = plot[0] + (first - lower) / (upper - lower) * (plot[2] - plot[0])
    x2 = plot[0] + (second - lower) / (upper - lower) * (plot[2] - plot[0])
    height = count / counts.max() * (plot[3] - plot[1]) * .88
    draw.rectangle((x1, plot[3] - height, x2, plot[3]), fill=LIGHT, outline=INK, width=2)
observed = inference.loc[inference["metric"] == "soft_cross_entropy", "mean_difference"].iloc[0]
x_observed = plot[0] + (observed - lower) / (upper - lower) * (plot[2] - plot[0])
draw.line((x_observed, plot[1], x_observed, plot[3]), fill=BLUE, width=10)
draw.text((x_observed - 360, plot[1] + 20), "Observed gain\nP = 0.005", font=font(31, True), fill=BLUE, spacing=6)
centered((plot[0], plot[3] + 20, plot[2], plot[3] + 110), "Patient-mean cross-entropy gain", 29, bold=True)

image.save(OUTPUT / "figure_compositional_graph_diffusion.png", dpi=(500, 500))
image.save(OUTPUT / "figure_compositional_graph_diffusion.tiff", compression="tiff_lzw", dpi=(500, 500))
image.save(OUTPUT / "figure_compositional_graph_diffusion.pdf", resolution=500)
print(OUTPUT / "figure_compositional_graph_diffusion.tiff")
