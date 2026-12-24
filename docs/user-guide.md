# User guide

## Installation

ypylib requires Python 3.11 or newer and is managed with
[uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/yaswant/ypylib && cd ypylib
uv sync                       # core + dev tools in .venv
uv sync --extra cartopy       # add optional mapping support
uv sync --all-extras          # all optional dependencies
```

Optional extras: `cartopy`, `basemap`, `iris`, `hdf4`. The `metdb` package
needed by `ypylib.mdbx` is only available inside the Met Office.

## Development

```bash
uv run pytest                 # run tests
uv run ruff check . && uv run ruff format .
uv tool install prek && prek install   # git hooks (pre-commit compatible)
uv run --group docs sphinx-build -b html docs docs/_build/html
```

## Examples

### Statistics

```python
import numpy as np
from ypylib import stats

x, y = stats.ecdf(np.random.normal(size=100))
print(stats.rmse(np.zeros(3), np.array([1.0, 2.0, 3.0])))
```

### Utilities

```python
from ypylib import utils

utils.doy2ymd(2024, 60)  # datetime(2024, 2, 29)
utils.nearest([1, 5, 9], 6)  # 5
cmap_r = utils.reverse_cmap("viridis")
```

### Plotting gridded XYZ data

```python
import numpy as np
from ypylib.utils import XYZ

x, y, z = (
    np.random.randint(60, 100, 500),
    np.random.randint(0, 40, 500),
    np.random.normal(3, 1, 500),
)
xyz = XYZ(x, y, z)
xyz.scatter().show()
xyz.mapdata(delta=(2, 2), plt_type="pcolormesh").show()  # needs cartopy
```

See [examples/utils_xyz.py](https://github.com/yaswant/ypylib/blob/master/examples/utils_xyz.py)
for a longer walkthrough.

### Scalar wind

```python
from ypylib.wind import ScalarWind

u, v = ScalarWind(10.0, 270.0).uv()
```

### Matplotlib defaults

```python
from ypylib import mplconfigx

mplconfigx.load()  # apply custom rcParams
mplconfigx.reset()
```
