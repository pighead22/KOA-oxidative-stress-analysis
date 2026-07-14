from pathlib import Path
import csv

import numpy as np
from PIL import Image, ImageDraw


ROOT = Path("/Users/a123123/Downloads/生信实验数据/wb_raw")
OUT = Path("/Users/a123123/Documents/New project/output/wb_densitometry")

# Three biological replicates, ordered Control then H2O2 within each pair.
# Coordinates were selected on the original 1344 x 1580 TIFF images.
CONFIG = {
    "SPP1": {
        "target": ROOT / "spp1/spp1(1).tif",
        "loading": ROOT / "spp1/spp1(1)-β-actin.tif",
        "loading_name": "beta-actin",
        "x": [205, 255, 355, 405, 505, 555],
        "target_y": [742, 742, 742, 742, 742, 742],
        "loading_y": [785, 785, 782, 782, 780, 780],
        "roi": (40, 26),
    },
    "CYBA": {
        "target": ROOT / "CYBA/cyba.tif",
        "loading": ROOT / "CYBA/cyba-β-actin.tif",
        "loading_name": "alpha-tubulin",
        "x": [470, 550, 770, 850, 1070, 1150],
        "target_y": [993, 990, 975, 970, 942, 938],
        "loading_y": [706, 704, 695, 692, 682, 680],
        "roi": (48, 24),
    },
    "COL2A1": {
        "target": ROOT / "COL2A1/COL2a1.tif",
        "loading": ROOT / "COL2A1/col2-α-tubulin.tif",
        "loading_name": "beta-actin",
        "x": [230, 290, 450, 510, 650, 710],
        "target_y": [748, 747, 742, 740, 735, 733],
        "loading_y": [875, 873, 866, 864, 858, 856],
        "roi": (42, 24),
    },
    "MMP13": {
        "target": ROOT / "MMP13/MMP13.tif",
        "loading": ROOT / "MMP13/mmp13-β-actin.tif",
        "loading_name": "beta-actin",
        "x": [220, 280, 400, 460, 600, 660],
        "target_y": [668, 666, 665, 663, 660, 658],
        "loading_y": [1012, 1010, 1005, 1003, 998, 996],
        "roi": (42, 24),
    },
}


def integrated_density(arr, x, y, width, height, pad=10):
    x0, x1 = int(x - width / 2), int(x + width / 2)
    y0, y1 = int(y - height / 2), int(y + height / 2)
    outer = arr[max(0, y0-pad):min(arr.shape[0], y1+pad), max(0, x0-pad):min(arr.shape[1], x1+pad)]
    mask = np.ones(outer.shape, dtype=bool)
    oy0, ox0 = y0 - max(0, y0-pad), x0 - max(0, x0-pad)
    mask[oy0:oy0+height, ox0:ox0+width] = False
    background = float(np.median(outer[mask]))
    roi = arr[y0:y1, x0:x1].astype(float)
    corrected = np.maximum(background - roi, 0)
    return float(corrected.sum()), background, (x0, y0, x1, y1)


def annotate(path, rois, output):
    image = Image.open(path).convert("RGB")
    draw = ImageDraw.Draw(image)
    for label, box in rois:
        draw.rectangle(box, outline="red", width=3)
        draw.text((box[0], max(0, box[1]-18)), label, fill="red")
    image.save(output)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for protein, cfg in CONFIG.items():
        target = np.asarray(Image.open(cfg["target"]).convert("L"))
        loading = np.asarray(Image.open(cfg["loading"]).convert("L"))
        w, h = cfg["roi"]
        target_boxes, loading_boxes = [], []
        for i, (x, ty, ly) in enumerate(zip(cfg["x"], cfg["target_y"], cfg["loading_y"])):
            target_id, target_bg, target_box = integrated_density(target, x, ty, w, h)
            loading_id, loading_bg, loading_box = integrated_density(loading, x, ly, w, h)
            group = "Control" if i % 2 == 0 else "H2O2"
            replicate = i // 2 + 1
            ratio = target_id / loading_id if loading_id else float("nan")
            rows.append({
                "Protein": protein,
                "Loading_control": cfg["loading_name"],
                "Biological_replicate": replicate,
                "Group": group,
                "Target_integrated_density": target_id,
                "Target_local_background": target_bg,
                "Loading_integrated_density": loading_id,
                "Loading_local_background": loading_bg,
                "Target_loading_ratio": ratio,
                "Target_ROI": f"{target_box[0]},{target_box[1]},{target_box[2]},{target_box[3]}",
                "Loading_ROI": f"{loading_box[0]},{loading_box[1]},{loading_box[2]},{loading_box[3]}",
            })
            target_boxes.append((f"{group[0]}{replicate}", target_box))
            loading_boxes.append((f"{group[0]}{replicate}", loading_box))
        annotate(cfg["target"], target_boxes, OUT / f"{protein}_target_ROIs.png")
        annotate(cfg["loading"], loading_boxes, OUT / f"{protein}_loading_ROIs.png")

    # Relative expression is the target/loading ratio scaled to the control mean for each protein.
    for protein in CONFIG:
        subset = [r for r in rows if r["Protein"] == protein]
        control_mean = np.mean([r["Target_loading_ratio"] for r in subset if r["Group"] == "Control"])
        for r in subset:
            r["Relative_expression_control_mean_1"] = r["Target_loading_ratio"] / control_mean

    fields = list(rows[0].keys())
    with (OUT / "WB_raw_densitometry_requantified.csv").open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    for r in rows:
        print(r["Protein"], r["Biological_replicate"], r["Group"],
              round(r["Target_integrated_density"], 1), round(r["Loading_integrated_density"], 1),
              round(r["Target_loading_ratio"], 4), round(r["Relative_expression_control_mean_1"], 4))


if __name__ == "__main__":
    main()
