# EnzymeAtlas

EnzymeAtlas is a bioinformatics portfolio project for retrieving, analysing, and visualising enzyme data.

## Project status

The project is at the initial setup stage. The Python environment and dependencies are defined. Analysis workflows are planned for later development.

## Python environment

Use CPython **3.15.2**. From the project root, check the interpreter version and create a virtual environment on a fresh checkout:

```sh
python3.15 --version
python3.15 -m venv .venv
```

If you already have this project's `.venv`, check it with `.venv/bin/python --version` and reuse it. The commands below invoke the environment's Python directly, so shell activation is optional.

For development, including pytest, install from the development lock and check for dependency conflicts:

```sh
.venv/bin/python -m pip install --only-binary=:all: --require-hashes -r requirements-dev.txt
.venv/bin/python -m pip check
```

For runtime dependencies alone, use the same install command with `requirements.txt`. The development lock already includes the runtime dependencies at the same versions. The lock files were resolved on macOS with Apple Silicon. Verify wheel availability and conditional dependencies before using them on another platform.

## Dependency updates

The `.in` files declare direct dependencies. The `.txt` files contain
exact direct and transitive pins and SHA-256 hashes for wheels. Platform
markers select `watchdog` on non-macOS platforms and `colorama` for Windows
development. Regenerate with the pinned universal resolver **uv 0.13.13**.
The previous pip-tools procedure on macOS evaluated markers only for its
host, so it omitted these two dependencies. Install uv in a separate
tooling environment and compile runtime first because the development
input constrains matching packages through `requirements.txt`.

```sh
python3.15 -m venv .venv/lock-uv
.venv/lock-uv/bin/python -m pip install --only-binary=:all: --no-deps uv==0.13.13
.venv/lock-uv/bin/uv --no-config pip compile requirements.in --universal --python-version 3.15.2 --no-build --generate-hashes --default-index https://pypi.org/simple --output-file requirements.txt
.venv/lock-uv/bin/uv --no-config pip compile requirements-dev.in --universal --python-version 3.15.2 --no-build --generate-hashes --default-index https://pypi.org/simple --output-file requirements-dev.txt
```

On Windows use `py -3.15` for the first command and the executables in
`.venv\lock-uv\Scripts\` for the others. Keep the existing output files in
place during regeneration so uv can reuse compatible pins. Review the
resulting dependency diff and verify a clean hash-checked install. Wheel
verification must evaluate the target platform's markers separately when
using pip from a foreign operating system.

## Project structure

- `data/raw/`: original input data.
- `data/processed/`: cleaned or transformed data.
- `src/`: reusable Python source code.
- `tests/`: automated tests.
- `notebooks/`: exploratory analyses and demonstrations.
- `docs/`: project documentation.
- `results/`: generated analysis outputs and figures.

