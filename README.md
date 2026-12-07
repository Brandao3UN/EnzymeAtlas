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

The `.in` files list direct dependencies. The generated `.txt` lock files pin exact versions of direct and transitive dependencies and record hashes for package files.

To regenerate the locks, create a separate tooling environment inside the ignored `.venv` directory. Lock generation was verified with Python 3.15.2, pip 26.2.2, and pip-tools 7.7.0. Compile the runtime lock first because `requirements-dev.in` uses it as a constraint:

```sh
.venv/bin/python -m venv .venv/lock-tools
.venv/lock-tools/bin/python -m pip install 'pip==26.2.2' 'pip-tools==7.7.0'
.venv/lock-tools/bin/python -m piptools compile --generate-hashes --index-url https://pypi.org/simple --pip-args='--only-binary=:all:' --output-file=requirements.txt requirements.in
.venv/lock-tools/bin/python -m piptools compile --generate-hashes --index-url https://pypi.org/simple --pip-args='--only-binary=:all:' --output-file=requirements-dev.txt requirements-dev.in
```

## Project structure

- `data/raw/`: original input data.
- `data/processed/`: cleaned or transformed data.
- `src/`: reusable Python source code.
- `tests/`: automated tests.
- `notebooks/`: exploratory analyses and demonstrations.
- `docs/`: project documentation.
- `results/`: generated analysis outputs and figures.

