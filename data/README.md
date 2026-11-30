# Generated data

This directory holds **generated** catalogue data used by the renderer. It is
tracked (via this README) only so the directory always exists in a checkout,
so a build or run can rely on `data/` being present. Everything else in here is
git-ignored and must not be committed (see the repo `.gitignore`).

## Gaia DR3 star catalogue

The star-catalogue helper (`scripts/gaia/download.py`) writes its Parquet
download here by default:

```sh
uv run --group gaia scripts/gaia/download.py download --max-magnitude 12 --output data/gaia_dr3.parquet
```

See `scripts/gaia/README.md` for options and the output schema. The renderer
loads this Parquet file directly through the `[star_catalog]` scene config;
there is no separate binary-conversion step.

## 600-cell mesh

`scripts/meshes/generate_600_cell.py` writes the triangle mesh of the 600-cell
on the 3-sphere here (~35 MB), for `scene-definitions/s3-600-cell.toml`:

```sh
uv run scripts/meshes/generate_600_cell.py
```

It also rewrites the committed wireframe texture
`resources/600-cell-wireframe.png`.
