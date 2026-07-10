from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "figures" / "main"
OUTPUT.mkdir(parents=True, exist_ok=True)

patient = pd.read_csv(ROOT / "tables" / "supplementary" / "inductive_graph_patient_metrics.tsv", sep="\t")
discovery = pd.read_csv(ROOT / "tables" / "main" / "inductive_graph_performance.tsv", sep="\t")
external = pd.read_csv(ROOT / "tables" / "main" / "inductive_graph_external_transfer.tsv", sep="\t")
null = pd.read_csv(ROOT / "tables" / "supplementary" / "inductive_graph_geometry_null.tsv", sep="\t")

WIDTH = 4200
HEIGHT = 3550
INK = "#17191C"
BLUE = "#1557A6"
GREY = "#A8ADB4"
LIGHT = "#E3E5E8"
WHITE = "#FFFFFF"
FONT = "C:/Windows/Fonts/arial.ttf"
BOLD = "C:/Windows/Fonts/arialbd.ttf"

image = Image.new("RGB", (WIDTH, HEIGHT), WHITE)
draw = ImageDraw.Draw(image)


def font(size, bold=False):
    return ImageFont.truetype(BOLD if bold else FONT, size)


def text_center(box, value, size, colour=INK, bold=False, spacing=6):
    left, top, right, bottom = box
    lines = value.split("\n")
    heights = [draw.textbbox((0, 0), line, font=font(size, bold))[3] for line in lines]
    total = sum(heights) + spacing * (len(lines) - 1)
    y = top + (bottom - top - total) / 2
    for line, height in zip(lines, heights):
        bounds = draw.textbbox((0, 0), line, font=font(size, bold))
        x = left + (right - left - (bounds[2] - bounds[0])) / 2
        draw.text((x, y), line, font=font(size, bold), fill=colour)
        y += height + spacing


def arrow(x1, y1, x2, y2, colour=INK, width=7):
    draw.line((x1, y1, x2, y2), fill=colour, width=width)
    angle = np.arctan2(y2 - y1, x2 - x1)
    length = 28
    spread = 0.52
    points = [
        (x2, y2),
        (x2 - length * np.cos(angle - spread), y2 - length * np.sin(angle - spread)),
        (x2 - length * np.cos(angle + spread), y2 - length * np.sin(angle + spread)),
    ]
    draw.polygon(points, fill=colour)


def panel_title(x, y, label, title):
    draw.text((x, y), label, font=font(58, True), fill=INK)
    draw.text((x + 82, y + 4), title, font=font(47, True), fill=INK)


panel_title(170, 110, "A", "Strictly inductive spatial workflow")
draw.text((1230, 205), "Nested selection stays inside the outer training patients", font=font(36), fill=INK)
boxes = [
    (230, 340, 980, 700, "Local programme\nscores"),
    (1190, 340, 1940, 700, "Patient-balanced\nlocal model"),
    (2150, 340, 2900, 700, "Held-out tissue\ncoordinate graph"),
    (3110, 340, 3970, 700, "Inductive spatial\nprobability"),
]
for left, top, right, bottom, label in boxes:
    draw.rounded_rectangle((left, top, right, bottom), radius=28, outline=INK, width=7, fill=WHITE)
    text_center((left, top, right, bottom), label, 42)
for first, second in zip(boxes[:-1], boxes[1:]):
    arrow(first[2] + 25, 520, second[0] - 25, 520)
arrow(2525, 705, 2525, 835, BLUE, 8)
text_center((1420, 820, 3630, 960), "Spatial coordinates only     No observed held-out states", 40, BLUE, True)
draw.line((150, 1020, 4050, 1020), fill=LIGHT, width=4)

panel_title(170, 1110, "B", "Nested patient-held-out log loss")
plot_b = (300, 1310, 1990, 3280)
draw.line((plot_b[0], plot_b[3], plot_b[2], plot_b[3]), fill=INK, width=5)
draw.line((plot_b[0], plot_b[1], plot_b[0], plot_b[3]), fill=INK, width=5)
maximum = max(patient["local_log_loss"].max(), patient["spatial_log_loss"].max()) * 1.08
for tick in np.linspace(0, maximum, 6):
    y = plot_b[3] - tick / maximum * (plot_b[3] - plot_b[1])
    draw.line((plot_b[0] - 12, y, plot_b[0], y), fill=INK, width=4)
    draw.text((plot_b[0] - 120, y - 20), f"{tick:.2f}", font=font(31), fill=INK)
x_local = 820
x_spatial = 1510
for _, row in patient.iterrows():
    y_local = plot_b[3] - row["local_log_loss"] / maximum * (plot_b[3] - plot_b[1])
    y_spatial = plot_b[3] - row["spatial_log_loss"] / maximum * (plot_b[3] - plot_b[1])
    draw.line((x_local, y_local, x_spatial, y_spatial), fill=GREY, width=5)
    draw.ellipse((x_local - 17, y_local - 17, x_local + 17, y_local + 17), fill=WHITE, outline=INK, width=4)
    draw.ellipse((x_spatial - 17, y_spatial - 17, x_spatial + 17, y_spatial + 17), fill=BLUE, outline=INK, width=4)
text_center((500, 3290, 1140, 3490), "Local", 38)
text_center((1190, 3290, 1840, 3490), "Inductive spatial", 38)
draw.text((65, 2140), "Log loss", font=font(39, True), fill=INK)

panel_title(2190, 1110, "C", "Frozen transfer across cohorts")
discovery_raw = discovery[discovery["method"].isin(["local", "inductive_spatial"])]
external_raw = external[external["method"].isin(["local", "inductive_spatial"])]
cohorts = {
    "Sonpatki": discovery_raw.set_index("method"),
    "Greenwald": external_raw[external_raw["cohort"] == "greenwald"].set_index("method"),
    "Ren": external_raw[external_raw["cohort"] == "ren"].set_index("method"),
}


def bar_chart(box, metric, title, maximum):
    left, top, right, bottom = box
    draw.text((left, top - 52), title, font=font(34, True), fill=INK)
    draw.line((left, bottom, right, bottom), fill=INK, width=4)
    draw.line((left, top, left, bottom), fill=INK, width=4)
    group_width = (right - left) / 3
    for index, (cohort, frame) in enumerate(cohorts.items()):
        center = left + group_width * (index + 0.5)
        values = [frame.loc["local", metric], frame.loc["inductive_spatial", metric]]
        for offset, value, colour in [(-48, values[0], WHITE), (48, values[1], BLUE)]:
            height = value / maximum * (bottom - top)
            draw.rectangle((center + offset - 38, bottom - height, center + offset + 38, bottom), fill=colour, outline=INK, width=4)
        text_center((center - group_width / 2, bottom + 8, center + group_width / 2, bottom + 95), cohort, 27)


bar_chart((2250, 1330, 3060, 1940), "log_loss", "Log loss", 1.75)
bar_chart((3180, 1330, 3990, 1940), "auroc", "AUROC", 1.0)
draw.rectangle((2540, 2045, 2580, 2085), fill=WHITE, outline=INK, width=4)
draw.text((2595, 2045), "Local", font=font(30), fill=INK)
draw.rectangle((3090, 2045, 3130, 2085), fill=BLUE, outline=INK, width=4)
draw.text((3145, 2045), "Inductive spatial", font=font(30), fill=INK)

panel_title(2190, 2230, "D", "Geometry-null test")
plot_d = (2300, 2440, 3990, 3280)
values = null["null_log_loss_gain"].to_numpy()
counts, edges = np.histogram(values, bins=24)
maximum_count = counts.max()
draw.line((plot_d[0], plot_d[3], plot_d[2], plot_d[3]), fill=INK, width=5)
draw.line((plot_d[0], plot_d[1], plot_d[0], plot_d[3]), fill=INK, width=5)
range_left = min(values.min(), -0.04)
range_right = 0.035
for count, first, second in zip(counts, edges[:-1], edges[1:]):
    x1 = plot_d[0] + (first - range_left) / (range_right - range_left) * (plot_d[2] - plot_d[0])
    x2 = plot_d[0] + (second - range_left) / (range_right - range_left) * (plot_d[2] - plot_d[0])
    height = count / maximum_count * (plot_d[3] - plot_d[1]) * 0.88
    draw.rectangle((x1, plot_d[3] - height, x2, plot_d[3]), fill=LIGHT, outline=INK, width=2)
observed = 0.026637507407926808
x_observed = plot_d[0] + (observed - range_left) / (range_right - range_left) * (plot_d[2] - plot_d[0])
draw.line((x_observed, plot_d[1], x_observed, plot_d[3]), fill=BLUE, width=10)
draw.text((x_observed - 280, plot_d[1] + 25), "Observed gain\nP = 0.005", font=font(34, True), fill=BLUE, spacing=8)
for tick in [-0.04, -0.02, 0, 0.02]:
    x = plot_d[0] + (tick - range_left) / (range_right - range_left) * (plot_d[2] - plot_d[0])
    draw.line((x, plot_d[3], x, plot_d[3] + 12), fill=INK, width=4)
    text_center((x - 90, plot_d[3] + 15, x + 90, plot_d[3] + 85), f"{tick:.2f}", 28)
text_center((2500, 3380, 3820, 3510), "Patient-mean log-loss gain", 34, INK, True)

image.save(OUTPUT / "figure_inductive_graph_diffusion.png", dpi=(500, 500))
image.save(OUTPUT / "figure_inductive_graph_diffusion.tiff", compression="tiff_lzw", dpi=(500, 500))
image.save(OUTPUT / "figure_inductive_graph_diffusion.pdf", resolution=500)
print(OUTPUT / "figure_inductive_graph_diffusion.tiff")
