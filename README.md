[![Scc Code Badge](https://sloc.xyz/github/yaswant/ypylib?category=code)](https://github.com/yaswant/ypylib)
[![Scc Comment Badge](https://sloc.xyz/github/yaswant/ypylib?category=comments)](https://github.com/yaswant/ypylib)

# ypylib

## Yaswant's Python Library

### sub-modules
- aeronetx (AERONET data extractor)
- geo (Geostationary satellite imagery manipulation tool)
- mdbx (Interrogate MetDB to extract or plot stored observations)
- mplconfigx (Load custom configuration for matplotlib)
- rpole_util (Convert an iris cube (and extract region) from
  rotated pole grid to regular grid)
- sdf (Scientific Data Format parser, hdf4/hdf5, netCDF)
- stats (General purpose statistical tool)
- utils (General purpose utilities)


### Install & develop

Requires Python >= 3.11 and [uv](https://docs.astral.sh/uv/).

```bash
uv sync                 # create .venv with core + dev dependencies
uv sync --all-extras    # also cartopy, basemap, iris, pyhdf
uv run pytest           # tests
prek install            # git hooks (uv tool install prek)
uv run --group docs sphinx-build -b html docs docs/_build/html   # docs
```

See [docs/user-guide.md](docs/user-guide.md) for usage examples.
