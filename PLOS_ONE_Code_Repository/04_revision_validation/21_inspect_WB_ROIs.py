from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont


ROOT = Path("/Users/a123123/Downloads/生信实验数据/wb_raw")
OUT = Path("/Users/a123123/Documents/New project/output/wb_densitometry/inspection")

FILES = {
    "SPP1_target": ROOT / "spp1/spp1(1).tif",
    "SPP1_loading": ROOT / "spp1/spp1(1)-β-actin.tif",
    "CYBA_target": ROOT / "CYBA/cyba.tif",
    "CYBA_loading": ROOT / "CYBA/cyba-β-actin.tif",
    "COL2A1_target": ROOT / "COL2A1/COL2a1.tif",
    "COL2A1_loading": ROOT / "COL2A1/col2-α-tubulin.tif",
    "MMP13_target": ROOT / "MMP13/MMP13.tif",
    "MMP13_loading": ROOT / "MMP13/mmp13-β-actin.tif",
}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    panels = []
    for label, path in FILES.items():
        arr = np.asarray(Image.open(path).convert("L"))
        # Contrast-only inspection image; measurements will use unmodified pixels.
        lo, hi = np.percentile(arr, [1, 99])
        shown = np.clip((arr.astype(float) - lo) * 255 / max(1, hi - lo), 0, 255).astype(np.uint8)
        shown = np.repeat(shown[:, :, None], 3, axis=2)
        image = Image.fromarray(shown)
        draw = ImageDraw.Draw(image)
        for x in range(0, shown.shape[1], 100):
            draw.line((x, 0, x, shown.shape[0] - 1), fill=(220, 220, 220), width=1)
            draw.text((x + 2, 8), str(x), fill=(255, 0, 0))
        for y in range(0, shown.shape[0], 100):
            draw.line((0, y, shown.shape[1] - 1, y), fill=(220, 220, 220), width=1)
            draw.text((2, y + 2), str(y), fill=(255, 0, 0))
        im = image
        im.thumbnail((670, 790))
        tile = Image.new("RGB", (700, 830), "white")
        tile.paste(im, ((700 - im.width) // 2, 35))
        ImageDraw.Draw(tile).text((12, 10), label, fill="black")
        panels.append(tile)
        tile.save(OUT / f"{label}.png")

    sheet = Image.new("RGB", (1400, 830 * 4), "white")
    for i, panel in enumerate(panels):
        sheet.paste(panel, ((i % 2) * 700, (i // 2) * 830))
    sheet.save(OUT / "all_wb_coordinate_grid.png")


if __name__ == "__main__":
    main()
