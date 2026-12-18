#!/usr/bin/env python3
"""Generate modern scientific checker/graticule textures for gr_raytracer.

Outputs:
  - resources/celestial_modern.png (4096x2048, 2:1 equirectangular sky graticule)
  - resources/disk_modern.png      (2048x2048, polar radial-azimuthal disc grid)

Run from the repository root:
  python3 scripts/textures/generate_checker_textures.py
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


def generate_celestial_texture(
    width: int = 4096,
    height: int = 2048,
    cols: int = 12,
    rows: int = 6,
) -> Image.Image:
    """Create a 2:1 equirectangular dark-observatory celestial graticule."""
    # Quadrant palettes: (dark_tile_rgb, light_tile_rgb)
    # Four distinct yet restrained dark-observatory tints make parity inversions
    # inside the Einstein ring and Kerr frame dragging immediately readable.
    quadrant_palettes = {
        (0, 0): (np.array([34, 52, 74]), np.array([48, 72, 100])),   # NW: blueprint slate
        (0, 1): (np.array([28, 56, 66]), np.array([40, 78, 92])),    # NE: observatory teal-slate
        (1, 0): (np.array([44, 46, 74]), np.array([62, 66, 102])),   # SW: dusk indigo
        (1, 1): (np.array([56, 46, 64]), np.array([78, 64, 88])),    # SE: warm slate-plum
    }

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

    # Fine 2x2 sub-grid lines (15 deg spacing)
    sub_color = (180, 208, 235, 38)
    sub_cols = cols * 2
    sub_rows = rows * 2
    for i in range(1, sub_cols):
        if i % 2 == 0:
            continue
        x = round(i * width / sub_cols)
        draw.line([(x, 0), (x, height)], fill=sub_color, width=2)
    for j in range(1, sub_rows):
        if j % 2 == 0:
            continue
        y = round(j * height / sub_rows)
        draw.line([(0, y), (width, y)], fill=sub_color, width=2)

    # Major cell gridlines (30 deg spacing)
    major_color = (190, 216, 240, 105)
    for i in range(cols + 1):
        x = round(i * width / cols)
        draw.line([(x, 0), (x, height)], fill=major_color, width=3)
    for j in range(rows + 1):
        y = round(j * height / rows)
        draw.line([(0, y), (width, y)], fill=major_color, width=3)

    # Accent prime meridian (u = 0.5, behind BH) and equator (v = 0.5)
    eq_y = height // 2
    mer_x = width // 2
    draw.line([(0, eq_y), (width, eq_y)], fill=(224, 174, 96, 210), width=6)
    draw.line([(mer_x, 0), (mer_x, height)], fill=(116, 206, 224, 210), width=6)
    # Anti-meridian seam (u = 0 / 1)
    draw.line([(0, 0), (0, height)], fill=(116, 206, 224, 130), width=4)
    draw.line([(width - 1, 0), (width - 1, height)], fill=(116, 206, 224, 130), width=4)

    # Clean cell labels (A1..F12) + subtle corner coordinate ticks
    row_letters = "ABCDEFGH"
    cell_w = width / cols
    cell_h = height / rows
    font_main = load_font(int(cell_h * 0.25))
    font_sub = load_font(int(cell_h * 0.085))

    for r in range(rows):
        lat_center = 90.0 - (r + 0.5) * (180.0 / rows)
        for c in range(cols):
            cx = (c + 0.5) * cell_w
            cy = (r + 0.5) * cell_h
            label = f"{row_letters[r]}{c + 1}"

            # Subtle dark halo behind text for crisp readability under lensing
            bbox = draw.textbbox((0, 0), label, font=font_main)
            tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
            tx = cx - tw / 2 - bbox[0]
            ty = cy - th / 2 - bbox[1]
            draw.text((tx + 2, ty + 2), label, font=font_main, fill=(10, 14, 22, 140))
            draw.text((tx, ty), label, font=font_main, fill=(220, 232, 245, 205))

            # Small degree marker in top-left of each cell (skip extreme polar distortion)
            if 0 < r < rows - 1:
                lon_deg = int(round((c - cols / 2) * (360.0 / cols)))
                lat_sign = "+" if lat_center > 0 else ""
                lon_sign = "+" if lon_deg > 0 else ""
                coord_text = f"{lat_sign}{int(lat_center)}° {lon_sign}{lon_deg}°"
                draw.text(
                    (c * cell_w + 18, r * cell_h + 14),
                    coord_text,
                    font=font_sub,
                    fill=(185, 208, 230, 115),
                )

    return pil_img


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
    # Smooth color stops from inner hot champagne-gold to outer burnt copper-slate
    c_inner = np.array([250.0, 224.0, 178.0])
    c_mid = np.array([224.0, 146.0, 74.0])
    c_outer = np.array([138.0, 68, 46.0])

    base = np.where(
        t[:, :, None] < 0.45,
        c_inner * (1.0 - t[:, :, None] / 0.45) + c_mid * (t[:, :, None] / 0.45),
        c_mid * (1.0 - (t[:, :, None] - 0.45) / 0.55)
        + c_outer * ((t[:, :, None] - 0.45) / 0.55),
    )

    # Checker modulation: crisp contrast between alternating cells while keeping the warm palette cohesive
    dark_factor = 0.62
    light_factor = 1.06
    mod = np.where(parity == 0, dark_factor, light_factor)[:, :, None]
    img = base * mod

    # Subtle cool-slate tint on alternating quadrants? Better: keep disc warm so it separates
    # cleanly from the cool dark-observatory sky, and use cardinal spokes + ring hairlines for orientation.
    # Anti-aliased radial ring hairlines and spoke hairlines
    ring_frac = (r * rings) % 1.0
    ring_dist = np.minimum(ring_frac, 1.0 - ring_frac) / rings * (size * 0.5)
    ring_line = np.clip(1.0 - ring_dist / 1.8, 0.0, 1.0)

    # Spoke angular distance in pixels
    sector_angle = 2.0 * math.pi / sectors
    phi_frac = (phi / sector_angle) % 1.0
    ang_dist = np.minimum(phi_frac, 1.0 - phi_frac) * sector_angle
    spoke_px = ang_dist * np.maximum(r, 1e-4) * (size * 0.5)
    spoke_line = np.clip(1.0 - spoke_px / 1.8, 0.0, 1.0)

    # Cardinal spokes (0, 90, 180, 270 deg) slightly bolder & brighter
    card_angle = math.pi / 2.0
    card_frac = (phi / card_angle) % 1.0
    card_px = np.minimum(card_frac, 1.0 - card_frac) * card_angle * np.maximum(r, 1e-4) * (size * 0.5)
    card_line = np.clip(1.0 - card_px / 3.0, 0.0, 1.0)

    # Blend dark crisp gridlines, then bright cardinal accents
    line_alpha = np.maximum(ring_line, spoke_line) * 0.65
    dark_grid = np.array([28.0, 20.0, 16.0])
    img = img * (1.0 - line_alpha[:, :, None]) + dark_grid * line_alpha[:, :, None]

    accent_color = np.array([255.0, 240.0, 210.0])
    card_alpha = card_line * 0.85
    img = img * (1.0 - card_alpha[:, :, None]) + accent_color * card_alpha[:, :, None]

    # Subtle inner edge highlight ring (near r=0.02) and outer edge rim (r=0.995)
    inner_rim = np.clip(1.0 - np.abs(r - 0.012) * (size * 0.5) / 3.0, 0.0, 1.0)
    outer_rim = np.clip(1.0 - np.abs(r - 0.994) * (size * 0.5) / 3.0, 0.0, 1.0)
    rim_alpha = np.maximum(inner_rim, outer_rim) * 0.75
    img = img * (1.0 - rim_alpha[:, :, None]) + accent_color * rim_alpha[:, :, None]

    return Image.fromarray(np.clip(img, 0, 255).astype(np.uint8), mode="RGB")


def main() -> None:
    RESOURCES_DIR.mkdir(parents=True, exist_ok=True)

    celestial_path = RESOURCES_DIR / "celestial_modern.png"
    celestial = generate_celestial_texture()
    celestial.save(celestial_path, optimize=True)
    print(f"Wrote {celestial_path} ({celestial.size[0]}x{celestial.size[1]})")

    disk_path = RESOURCES_DIR / "disk_modern.png"
    disk = generate_disk_texture()
    disk.save(disk_path, optimize=True)
    print(f"Wrote {disk_path} ({disk.size[0]}x{disk.size[1]})")


if __name__ == "__main__":
    main()
