# EnzymeAtlas

EnzymeAtlas is a bioinformatics portfolio project for retrieving, analysing, and visualising enzyme data.

## Project status

The project is at the initial setup stage. The Python environment and dependencies are defined. Analysis workflows are planned for later development.

## Python environment

Use standard CPython 3.15. The validation baseline is **3.15.2** on macOS
arm64. The same lockfiles have been checked for Windows x86-64 and Linux
x86-64 with glibc 2.28-compatible wheels. See
[MVP validation](docs/mvp_validation.md#platform-compatibility-and-release-status)
for the distinction between local execution and verification of foreign wheels.

From the project root on macOS or Linux:

```sh
python3.15 --version
python3.15 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: --require-hashes -r requirements-dev.txt
.venv/bin/python -m pip check
.venv/bin/python -m pytest -q
.venv/bin/python -m streamlit run app.py
```

From PowerShell on Windows, with CPython 3.15 installed:

```powershell
py -3.15 --version
py -3.15 -m venv .venv
.venv\Scripts\python.exe -m pip install --only-binary=:all: --require-hashes -r requirements-dev.txt
.venv\Scripts\python.exe -m pip check
.venv\Scripts\python.exe -m pytest -q
.venv\Scripts\python.exe -m streamlit run app.py
```

Use `requirements.txt` in the install command for app runtime only. The
development lock includes the runtime pins and pytest. An existing compatible
`.venv` can be reused. These commands do not require shell activation.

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

For eventual Community Cloud use, select **Python 3.15** explicitly and
point to `app.py` with the root `requirements.txt`. Cloud defaults to 3.12.
The target Linux resolution was checked locally. A deployment smoke test
is still needed with the platform's actual interpreter and installer.
[Community Cloud deployment documentation](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/deploy)

## Project structure

- `data/raw/`: original input data.
- `data/processed/`: cleaned or transformed data.
- `src/`: reusable Python source code.
- `tests/`: automated tests.
- `notebooks/`: exploratory analyses and demonstrations.
- `docs/`: project documentation.
- `results/`: generated analysis outputs and figures.

