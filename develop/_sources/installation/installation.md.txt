# PyFEM Installation

PyFEM supports Python 3.9 through 3.14 and is installed with `pip` from a
clone of its Git repository. The installation creates two commands:

- `pyfem`, which runs an input file from the command line;
- `pyfem-gui`, which starts the graphical user interface (GUI). The GUI is
  optional and needs the extra package PySide6; see
  [Install the GUI](#installation-gui).

```{warning}
Python 3.15 is not supported. Do not continue if the selected interpreter is
Python 3.15. PyFEM or one of its dependencies may not yet be compatible with
that version. Use Python 3.9–3.14 instead.
```

## Quick installation

If you want to use PyFEM to run your own finite element simulations but do not
plan to develop new features, this quick installation guide is for you.

### Windows (Command Prompt)

Open **Command Prompt** (`cmd.exe`) and run:

```bat
git clone https://github.com/jjcremmers/PyFEM.git

cd PyFEM

python -m venv pyfem-env

pyfem-env\Scripts\activate.bat

python -m pip install .
```

Install Python 3.9 through 3.14 from [python.org](https://www.python.org/downloads/)
and Git from [git-scm.com](https://git-scm.com/) if they are not already
available. When installing Python, enable **Add Python to PATH**.

### Linux or WSL

In a terminal (or a WSL shell), run:

```bash
git clone https://github.com/jjcremmers/PyFEM.git

cd PyFEM

python -m venv pyfem-env

source pyfem-env/bin/activate

python -m pip install .
```

On Debian or Ubuntu, install the system prerequisites first if necessary:

```bash
sudo apt-get update

sudo apt-get install python3 python3-venv python3-pip git
```

### macOS

In Terminal, run:

```bash
git clone https://github.com/jjcremmers/PyFEM.git

cd PyFEM

python3 -m venv pyfem-env

source pyfem-env/bin/activate

python -m pip install .
```

If Python or Git is not installed, install them with [Homebrew](https://brew.sh/):

```bash
brew install python git
```

(installation-gui)=
### Install the GUI

The GUI uses Qt through the PySide6 package. Its Geometry page uses Gmsh and
PyVista, and needs Python 3.10 or newer. Install PyFEM with the `gui`
extra, in the same folder and with the virtual environment active:

```bash
python -m pip install ".[gui]"
```

On Windows Command Prompt the command is the same. Then start the GUI with:

```bash
pyfem-gui
```

`python -m pyfem.gui.app` does the same. [Getting started with the
GUI](../introduction/gui.md) shows how to open, change and run a model.

- **Windows and macOS:** PySide6 includes everything Qt needs.
- **WSL:** on Windows 11, WSL shows the window on the Windows desktop
  (WSLg); no X server is needed. On Windows 10, run the GUI from Windows
  instead.
- **Linux:** a minimal installation can lack libraries that Qt needs. When
  `pyfem-gui` stops with an error about the `xcb` platform plugin, install
  them. On Debian or Ubuntu:

  ```bash
  sudo apt-get install libgl1 libegl1 libxkbcommon-x11-0 libxcb-cursor0
  ```

  Gmsh, for the Geometry page, also needs:

  ```bash
  sudo apt-get install libglu1-mesa libxft2 libxcursor1 libxinerama1
  ```
- **Licence:** PyFEM has the MIT licence. Gmsh, which pip installs as a separate
  package, has the GPL (version 2 or later). Check its terms before you distribute
  a bundle that includes it.

## Advanced installation

Activate the virtual environment before you run the commands in this
section. The core installation includes VTK output. The extras add optional
packages:

| Extra | Installs |
|---|---|
| `gui` | PySide6, Gmsh, PyVista and pyvistaqt, for the GUI and `pyfem.mesher` |
| `dev` | pytest, coverage and other development tools |
| `docs` | Sphinx and its extensions, to build this manual |
| `all` | every optional package for running PyFEM (now the same as `gui`) |

Combine extras with a comma, for example `".[dev,gui]"`.

### Windows (Command Prompt)

For an editable development installation, changes to the source are available
without reinstalling:

```bat
cd PyFEM

pyfem-env\Scripts\activate.bat

python -m pip install -e ".[dev]"
```

To develop the GUI as well, use `python -m pip install -e ".[dev,gui]"`. To install the
latest source directly from GitHub instead:

```bat
python -m pip install git+https://github.com/jjcremmers/PyFEM.git
```

### Linux or WSL

For an editable development installation, changes to the source are available
without reinstalling:

```bash
cd PyFEM

source pyfem-env/bin/activate

python -m pip install -e ".[dev]"
```

To develop the GUI as well, use `python -m pip install -e ".[dev,gui]"`. To install the
latest source directly from GitHub instead:

```bash
python -m pip install git+https://github.com/jjcremmers/PyFEM.git
```

On Linux, the GUI may need extra system libraries; see
[Install the GUI](#installation-gui).

### macOS

For an editable development installation, changes to the source are available
without reinstalling:

```bash
cd PyFEM

source pyfem-env/bin/activate

python -m pip install -e ".[dev]"
```

To develop the GUI as well, use `python -m pip install -e ".[dev,gui]"`. To install the
latest source directly from GitHub instead:

```bash
python -m pip install git+https://github.com/jjcremmers/PyFEM.git
```

The GUI runs as a native macOS application; XQuartz is not needed.

## Verify the installation

With the virtual environment active, run:

```bash
pyfem --version

pyfem --help
```

You can also run an example from the repository:

```bash
cd examples/ch02

pyfem PatchTest8.pro
```

If you installed the GUI, check that its window opens:

```bash
pyfem-gui
```

To verify the Python API:

```python
from pyfem import run

results = run("examples/ch02/PatchTest8.pro")
print(results["globdat"].state)
```

### Run the unit tests

The development dependencies include `pytest` and `coverage`. If you have not
installed them yet, activate the virtual environment and run:

```bash
python -m pip install -e ".[dev]"
```

PyFEM also provides shortcuts through the `pyfem` command:

```bash
pyfem -test       # Run the unit tests

pyfem -coverage   # Run tests, print coverage, and create an HTML report
```

Both commands create the HTML report at `htmlcov/index.html`, which can be opened in a browser.
The `-coverage` shortcut also prints the coverage summary in the terminal.

### Build the manual

Install the `docs` extra, then build the HTML pages of this manual from the
repository folder:

```bash
python -m pip install -e ".[docs]"

sphinx-build doc doc/_build/html
```

Open `doc/_build/html/index.html` in a browser. `tools/build_pdf.sh` makes
the PDF version; it also needs a TeX installation with XeLaTeX.

## Updating, uninstalling, and troubleshooting

From the cloned repository, update an existing installation with:

```bash
git pull origin main

python -m pip install --upgrade .
```

Add the extras you use, for example `python -m pip install --upgrade ".[gui]"`.
An editable installation (`-e`) follows the source; it only needs
`pip install -e .` again when the dependencies or the version change.

Uninstall PyFEM with:

```bash
python -m pip uninstall pyfem
```

If `pyfem` cannot be found, activate `pyfem-env` again. On Linux or macOS,
`which pyfem` shows the executable location; on Windows Command Prompt, use
`where pyfem`. For a broken installation, reinstall it with:

```bash
python -m pip install --force-reinstall .
```
