#!/usr/bin/env -S uv run python
"""Generate diagnostic coordinate-grid textures for gr_raytracer.

Outputs:
  - resources/celestial.png (4096x2048, 2:1 equirectangular sky graticule)
  - resources/disk.png      (2048x2048, polar radial-azimuthal disc grid)
  - resources/sphere.png    (2048x1024, 2:1 equirectangular sphere grid)

Run from the repository root:
  uv run scripts/textures/create_uv_map.py
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(__file__).resolve().parents[2]
RESOURCES_DIR = REPO_ROOT / "resources"

FONT_CANDIDATES = [
    "/System/Library/Fonts/SFNSMono.ttf",
    "/System/Library/Fonts/Menlo.ttc",
    "/System/Library/Fonts/HelveticaNeue.ttc",
    "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationMono-Regular.ttf",
]


def load_font(size: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    for path in FONT_CANDIDATES:
        if Path(path).exists():
            try:
                return ImageFont.truetype(path, size=size)
            except OSError:
                continue
    return ImageFont.load_default()


def generate_equirectangular_grid(
    width: int,
    height: int,
    cols: int,
    rows: int,
    quadrant_palettes: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]],
    equator_color: tuple[int, int, int, int],
    meridian_color: tuple[int, int, int, int],
) -> Image.Image:
    """Create a 2:1 equirectangular graticule with crisp A1..F12 labels."""
    u = (np.arange(width, dtype=np.float64) + 0.5) / width
    v = (np.arange(height, dtype=np.float64) + 0.5) / height
    uu, vv = np.meshgrid(u, v)

    col_idx = np.floor(uu * cols).astype(np.int32)
    row_idx = np.floor(vv * rows).astype(np.int32)
    parity = (col_idx + row_idx) & 1

    q_row = (vv >= 0.5).astype(np.int32)
    q_col = (uu >= 0.5).astype(np.int32)

    img = np.zeros((height, width, 3), dtype=np.float64)
    for (qr, qc), (c_dark, c_light) in quadrant_palettes.items():
        mask = (q_row == qr) & (q_col == qc)
        img[mask & (parity == 0)] = c_dark
        img[mask & (parity == 1)] = c_light

    # Subtle polar darkening so poles feel grounded without harsh pinching
    lat_cos = np.sin(np.pi * vv)
    shade = 0.86 + 0.14 * np.clip(lat_cos, 0.0, 1.0)
    img *= shade[:, :, None]

    pil_img = Image.fromarray(np.clip(img, 0, 255).astype(np.uint8), mode="RGB")
    draw = ImageDraw.Draw(pil_img, "RGBA")

    scale = max(1, width // 2048)

    # Fine 2x2 sub-grid lines (15 deg spacing for 12x6)
    sub_color = (180, 208, 235, 38)
    sub_cols = cols * 2
    sub_rows = rows * 2
    for i in range(1, sub_cols):
        if i % 2 == 0:
            continue
        x = round(i * width / sub_cols)
        draw.line([(x, 0), (x, height)], fill=sub_color, width=scale)
    for j in range(1, sub_rows):
        if j % 2 == 0:
            continue
        y = round(j * height / sub_rows)
        draw.line([(0, y), (width, y)], fill=sub_color, width=scale)

    # Major cell gridlines
    major_color = (190, 216, 240, 105)
    for i in range(cols + 1):
        x = round(i * width / cols)
        draw.line([(x, 0), (x, height)], fill=major_color, width=max(2, int(1.5 * scale)))
    for j in range(rows + 1):
        y = round(j * height / rows)
        draw.line([(0, y), (width, y)], fill=major_color, width=max(2, int(1.5 * scale)))

    # Accent equator (v = 0.5, theta = pi/2) and prime meridian (u = 0.5, phi = 0)
    eq_y = height // 2
    mer_x = width // 2
    draw.line([(0, eq_y), (width, eq_y)], fill=equator_color, width=3 * scale)
    draw.line([(mer_x, 0), (mer_x, height)], fill=meridian_color, width=3 * scale)
    # Anti-meridian seam (u = 0 / 1, phi = +-pi)
    seam_color = (*meridian_color[:3], 130)
    draw.line([(0, 0), (0, height)], fill=seam_color, width=2 * scale)
    draw.line([(width - 1, 0), (width - 1, height)], fill=seam_color, width=2 * scale)

    # Clean cell labels only (A1..F12): row A-F is north->south, col 1-12 is azimuth
    row_letters = "ABCDEFGH"
    cell_w = width / cols
    cell_h = height / rows
    font_main = load_font(int(cell_h * 0.27))

    for r in range(rows):
        for c in range(cols):
            cx = (c + 0.5) * cell_w
            cy = (r + 0.5) * cell_h
            label = f"{row_letters[r]}{c + 1}"

            bbox = draw.textbbox((0, 0), label, font=font_main)
            tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
            tx = cx - tw / 2 - bbox[0]
            ty = cy - th / 2 - bbox[1]
            draw.text((tx + scale, ty + scale), label, font=font_main, fill=(10, 14, 22, 140))
            draw.text((tx, ty), label, font=font_main, fill=(224, 235, 246, 210))

    return pil_img


def generate_celestial_texture(width: int = 4096, height: int = 2048) -> Image.Image:
    """Create a 2:1 equirectangular dark-observatory celestial graticule."""
    quadrant_palettes = {
        (0, 0): (np.array([34, 52, 74]), np.array([48, 72, 100])),   # NW: blueprint slate
        (0, 1): (np.array([28, 56, 66]), np.array([40, 78, 92])),    # NE: observatory teal-slate
        (1, 0): (np.array([44, 46, 74]), np.array([62, 66, 102])),   # SW: dusk indigo
        (1, 1): (np.array([56, 46, 64]), np.array([78, 64, 88])),    # SE: warm slate-plum
    }
    return generate_equirectangular_grid(
        width=width,
        height=height,
        cols=12,
        rows=6,
        quadrant_palettes=quadrant_palettes,
        equator_color=(224, 174, 96, 210),
        meridian_color=(116, 206, 224, 210),
    )


def generate_sphere_texture(width: int = 2048, height: int = 1024) -> Image.Image:
    """Create a matching 2:1 equirectangular coordinate grid for Sphere primitives."""
    quadrant_palettes = {
        (0, 0): (np.array([58, 74, 86]), np.array([80, 102, 118])),
        (0, 1): (np.array([48, 80, 78]), np.array([68, 110, 108])),
        (1, 0): (np.array([86, 68, 56]), np.array([116, 92, 76])),
        (1, 1): (np.array([82, 60, 70]), np.array([112, 82, 96])),
    }
    return generate_equirectangular_grid(
        width=width,
        height=height,
        cols=12,
        rows=6,
        quadrant_palettes=quadrant_palettes,
        equator_color=(236, 196, 128, 220),
        meridian_color=(150, 220, 232, 220),
    )


def generate_disk_texture(
    size: int = 2048,
    rings: int = 8,
    sectors: int = 24,
) -> Image.Image:
    """Create a polar radial-azimuthal disc grid matching Disc UV mapping.

    In gr_raytracer (src/scene_objects/disc.rs):
      u = 0.5 + 0.5 * r_normalized * cos(phi)
      v = 0.5 + 0.5 * r_normalized * sin(phi)
    """
    coords = (np.arange(size, dtype=np.float64) + 0.5) / size
    uu, vv = np.meshgrid(coords, coords)
    dx = (uu - 0.5) * 2.0
    dy = (vv - 0.5) * 2.0

    r = np.hypot(dx, dy)
    phi = np.mod(np.arctan2(dy, dx), 2.0 * math.pi)

    r_clamped = np.clip(r, 0.0, 0.999999)
    ring_idx = np.floor(r_clamped * rings).astype(np.int32)
    sector_idx = np.floor(phi / (2.0 * math.pi) * sectors).astype(np.int32)
    parity = (ring_idx + sector_idx) & 1

    # Radial thermal-instrument ramp: bright pale gold near ISCO -> warm amber -> deep bronze outside
    t = np.clip(r, 0.0, 1.0)
    c_inner = np.array([250.0, 224.0, 178.0])
    c_mid = np.array([224.0, 146.0, 74.0])
    c_outer = np.array([138.0, 68.0, 46.0])

    base = np.where(
        t[:, :, None] < 0.45,
        c_inner * (1.0 - t[:, :, None] / 0.45) + c_mid * (t[:, :, None] / 0.45),
        c_mid * (1.0 - (t[:, :, None] - 0.45) / 0.55)
        + c_outer * ((t[:, :, None] - 0.45) / 0.55),
    )

    mod = np.where(parity == 0, 0.62, 1.06)[:, :, None]
    img = base * mod

    # Anti-aliased radial ring hairlines and spoke hairlines
    ring_frac = (r * rings) % 1.0
    ring_dist = np.minimum(ring_frac, 1.0 - ring_frac) / rings * (size * 0.5)
    ring_line = np.clip(1.0 - ring_dist / 1.8, 0.0, 1.0)

    sector_angle = 2.0 * math.pi / sectors
    phi_frac = (phi / sector_angle) % 1.0
    ang_dist = np.minimum(phi_frac, 1.0 - phi_frac) * sector_angle
    spoke_px = ang_dist * np.maximum(r, 1e-4) * (size * 0.5)
    spoke_line = np.clip(1.0 - spoke_px / 1.8, 0.0, 1.0)

    card_angle = math.pi / 2.0
    card_frac = (phi / card_angle) % 1.0
    card_px = np.minimum(card_frac, 1.0 - card_frac) * card_angle * np.maximum(r, 1e-4) * (size * 0.5)
    card_line = np.clip(1.0 - card_px / 3.0, 0.0, 1.0)

    line_alpha = np.maximum(ring_line, spoke_line) * 0.65
    dark_grid = np.array([28.0, 20.0, 16.0])
    img = img * (1.0 - line_alpha[:, :, None]) + dark_grid * line_alpha[:, :, None]

    accent_color = np.array([255.0, 240.0, 210.0])
    card_alpha = card_line * 0.85
    img = img * (1.0 - card_alpha[:, :, None]) + accent_color * card_alpha[:, :, None]

    inner_rim = np.clip(1.0 - np.abs(r - 0.012) * (size * 0.5) / 3.0, 0.0, 1.0)
    outer_rim = np.clip(1.0 - np.abs(r - 0.994) * (size * 0.5) / 3.0, 0.0, 1.0)
    rim_alpha = np.maximum(inner_rim, outer_rim) * 0.75
    img = img * (1.0 - rim_alpha[:, :, None]) + accent_color * rim_alpha[:, :, None]

    return Image.fromarray(np.clip(img, 0, 255).astype(np.uint8), mode="RGB")


def main() -> None:
    RESOURCES_DIR.mkdir(parents=True, exist_ok=True)

    celestial_path = RESOURCES_DIR / "celestial.png"
    celestial = generate_celestial_texture()
    celestial.save(celestial_path, optimize=True)
    print(f"Wrote {celestial_path} ({celestial.size[0]}x{celestial.size[1]})")

    disk_path = RESOURCES_DIR / "disk.png"
    disk = generate_disk_texture()
    disk.save(disk_path, optimize=True)
    print(f"Wrote {disk_path} ({disk.size[0]}x{disk.size[1]})")

    sphere_path = RESOURCES_DIR / "sphere.png"
    sphere = generate_sphere_texture()
    sphere.save(sphere_path, optimize=True)
    print(f"Wrote {sphere_path} ({sphere.size[0]}x{sphere.size[1]})")


if __name__ == "__main__":
    main()
