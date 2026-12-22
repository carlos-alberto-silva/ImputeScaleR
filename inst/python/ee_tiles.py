"""Read an Earth Engine image as GeoTIFF tiles, splitting requests that are too large."""
import os, time
from concurrent.futures import ThreadPoolExecutor
import ee

HARD = ("memory", "too large", "timed out", "too many", "limit", "exceed")


def _tile(image, crs, scale, x0, y0, i, j, w, h, folder):
    request = {"expression": image, "fileFormat": "GEO_TIFF", "grid": {
        "dimensions": {"width": w, "height": h}, "crsCode": crs,
        "affineTransform": {"scaleX": scale, "shearX": 0, "translateX": x0 + i * scale,
                            "shearY": 0, "scaleY": -scale, "translateY": y0 - j * scale}}}
    error = None
    for attempt in range(5):
        try:
            data = ee.data.computePixels(request)
            path = os.path.join(folder, "tile_%d_%d.tif" % (i, j))
            with open(path, "wb") as f:
                f.write(data)
            return [path]
        except Exception as e:
            error = e
            text = str(e).lower()
            busy = "429" in text or "too many requests" in text or "concurrent" in text
            if not busy and any(k in text for k in HARD) and min(w, h) >= 32:
                a, b, out = w // 2, h // 2, []
                for di, dj, ww, hh in ((0, 0, a, b), (a, 0, w - a, b), (0, b, a, h - b), (a, b, w - a, h - b)):
                    out += _tile(image, crs, scale, x0, y0, i + di, j + dj, ww, hh, folder)
                return out
            time.sleep(2 ** attempt)
    raise error


def fetch(image, crs, scale, x0, y0, nx, ny, tile, folder, workers=6):
    cells = [(i, j) for j in range(0, ny, tile) for i in range(0, nx, tile)]
    with ThreadPoolExecutor(workers) as pool:
        parts = list(pool.map(lambda c: _tile(image, crs, scale, x0, y0, c[0], c[1], min(tile, nx - c[0]),
                                              min(tile, ny - c[1]), folder), cells))
    return [p for part in parts for p in part]
