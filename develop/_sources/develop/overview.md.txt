# Developer's Guide

This guide provides comprehensive documentation for extending PyFEM with new
finite element formulations, material models, solution algorithms, and I/O
modules. Each section includes theoretical background, implementation examples,
and best practices.

## Overview

PyFEM is designed to be extensible, allowing researchers and developers to
implement new capabilities while leveraging existing infrastructure. The
modular architecture separates concerns into distinct components:

- **Elements**: Define finite element formulations and local computations
- **Materials**: Implement constitutive laws relating stress to strain
- **Solvers**: Orchestrate the solution process and convergence
- **I/O Modules**: Handle input/output and data management
- **Mesher**: Makes 3D geometry and meshes, for the GUI and for scripts

All implementations follow object-oriented design patterns and integrate
seamlessly with PyFEM's assembly routines, DOF management, and output system.

## Theoretical Foundation

The implementations in PyFEM are based on the textbook:

> **"Non-Linear Finite Element Analysis of Solids and Structures"**
> 
> by R. de Borst, M.A. Crisfield, J.J.C. Remmers and C.V. Verhoosel
> 
> John Wiley & Sons, 2012, ISBN 978-0470666449

Throughout the developer guides, specific equations and algorithms from this
book are referenced to provide theoretical context for implementations.

## Development Topics

```{toctree}
:hidden:
:titlesonly:

elements_dev.md
materials_dev.md
solvers_dev.md
io_dev.md
mesher_dev.md
```

### Element Development

Learn how to implement new finite element formulations including shape
functions, strain-displacement relations, and element matrix assembly.

See [Developing Element Classes](elements_dev.md).

Key topics:

- Element class structure and inheritance
- B-matrix computation for various element types
- Integration with material models
- Mass matrices for dynamic analysis
- Patch tests and validation

### Material Model Development

Implement constitutive laws defining stress-strain relationships for linear
elastic, elastoplastic, and cohesive zone models.

See [Developing Material Models](materials_dev.md).

Key topics:

- Material class structure
- Elastic materials (plane stress, plane strain)
- Plasticity with hardening (von Mises, Drucker-Prager)
- Cohesive zone models for fracture
- State variable management
- Consistent tangent operators

### Solver Development

Create solution algorithms for static, dynamic, and stability analysis
including Newton-Raphson, arc-length, and explicit time integration.

See [Developing Solver Modules](solvers_dev.md).

Key topics:

- Solver class structure and flow control
- Newton-Raphson iteration
- Arc-length methods for snap-back problems
- Explicit dynamics solvers
- Convergence criteria and error handling
- Load stepping strategies

### I/O Module Development

Develop input/output modules for reading problem definitions, writing results
in various formats (text, binary, VTK), and managing data flow.

See [Developing I/O Modules](io_dev.md).

Key topics:

- I/O module structure and integration
- Text-based output writers
- Binary formats (HDF5)
- VTK files for visualization
- Time history tracking
- State saving and restoration

### Mesher Development

Extend the package that makes 3D geometry and meshes, and the Geometry page of the
GUI.

See [The mesher and the Geometry page](mesher_dev.md).

## Getting Started

### Prerequisites

Before developing new modules, familiarize yourself with:

1. **Python programming**: Object-oriented design, NumPy arrays
2. **Finite element theory**: Chapters 1-4 of the textbook
3. **PyFEM structure**: Run existing examples to understand workflow
4. **Version control**: Git basics for contributing code

### Development Workflow

1. **Study existing implementations**: Review similar elements/materials/solvers
2. **Design your module**: Plan class structure and methods
3. **Implement incrementally**: Start with simple cases, add complexity
4. **Test thoroughly**: Unit tests, patch tests, benchmark problems
5. **Document clearly**: Docstrings, equations, usage examples
6. **Contribute back**: Submit pull requests to the main repository

## Code Style and Conventions

### Naming Conventions

- **Classes**: `PascalCase` (e.g., `SmallStrainContinuum`)
- **Methods**: `camelCase` (e.g., `getTangentStiffness`)
- **Variables**: `camelCase` or `snake_case` consistently
- **Constants**: `UPPER_CASE`

### Documentation

All classes and methods should include docstrings:

```python
class MyElement(Element):
    """Brief description of element.
    
    Detailed explanation including theoretical basis,
    assumptions, and references to the textbook.
    
    Parameters:
        param1: Description
        param2: Description
    """
    
    def myMethod(self, arg1, arg2):
        """Brief method description.
        
        Args:
            arg1: Description
            arg2: Description
            
        Returns:
            Description of return value
        """
        pass
```

### Type Hints

Use type hints for clarity:

```python
from typing import Tuple
import numpy as np

def getStress(self, strain: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute stress and tangent."""
    return sigma, tangent
```

## Testing Guidelines

All new modules should include:

1. **Unit tests**: Test individual methods in isolation
2. **Integration tests**: Test with complete analyses
3. **Validation tests**: Compare against analytical solutions
4. **Regression tests**: Ensure changes don't break existing functionality

Place tests in the `test/` directory:

```
test/
    test_my_element.py
    test_my_material.py
    test_my_solver.py
```

## Contributing

To contribute your developments to PyFEM:

1. Fork the repository on GitHub
2. Create a feature branch
3. Implement and test your module
4. Document thoroughly
5. Submit a pull request

See the PyFEM repository for detailed contribution guidelines:
https://github.com/jjcremmers/PyFEM

## Releases and the published manual

The manual is published on GitHub Pages, from the branch `gh-pages`:

| Address | Contents | Published when |
| --- | --- | --- |
| <https://jjcremmers.github.io/PyFEM/latest/> | manual of the newest commit on `main` | every push to `main` |
| <https://jjcremmers.github.io/PyFEM/develop/> | manual of the newest commit on `develop`; <https://jorisremmers.com/pyfem/develop/> forwards to it | every push to `develop` |
| `https://jjcremmers.github.io/PyFEM/<version>/` | manual of a release, for example `2026.12/` | the push that makes the release |
| `https://jjcremmers.github.io/PyFEM/versions.json` | list of Latest, Develop and every release | all of these |

Each manual is also built as a PDF (`tools/build_pdf.sh`, with XeLaTeX) and
stored as a file of a GitHub release (`tools/upload_pdf.sh`):

| PDF | Stored in | Replaced |
| --- | --- | --- |
| `PyFEM-latest.pdf` | the pre-release `manual-latest`, which only holds this file | on every push to `main` |
| `PyFEM-develop.pdf` | the pre-release `manual-develop`, which only holds this file | on every push to `develop` |
| `PyFEM-<version>.pdf` | the GitHub release `<version>`, created with generated notes if it does not exist | when the release is overridden |

`versions.json` lists the download address of each PDF, and the versions page
links to it. When a PDF cannot be built or uploaded, the HTML manual is still
published, without a PDF link, and the workflow run fails. To build a PDF
locally, run `tools/build_pdf.sh latest`; this needs a TeX installation with
`xelatex` and `latexmk`.

The overview of all versions is a page of the website,
<https://jorisremmers.com/pyfem/versions/> (`_pages/pyfem-versions.md` in the
repository `jjcremmers.github.io`). It reads `versions.json`, so a new release
appears there without a change to the website; only the book edition (1.0) is
fixed in that page. <https://jjcremmers.github.io/PyFEM/> forwards to it.

The workflow `.github/workflows/publish-docs.yml` does this with
`tools/publish_docs.sh`, which builds the manual, copies it into `latest/`,
`develop/` or `<version>/` of the `gh-pages` branch, regenerates
`versions.json`, and commits and pushes the branch. The workflow
`documentation.yml` only checks that the manual builds, also for pull requests.

`latest` holds the most important bug fixes and improvements since the latest
release. `develop` holds the newest developments, such as new models and the
graphical user interface, which may still change. Other branches are not
published. GitHub runs the workflow and the scripts of the branch that is
pushed, so a change to them has to be made on both `main` and `develop`.

A release is scheduled with `make_release.sh` and made by the workflow on the
next push:

```bash
./make_release.sh            # schedule release YYYY.MM of the current month
git commit -m "..."          # the scheduled files are staged
git push                     # the workflow tags and publishes the release
```

`make_release.sh` writes the version to the file `.release`, sets
`__version__` in `pyfem/__init__.py` and the version and date in
`CITATION.cff`, and stages the three files; it does not commit, tag or push.
On a push to `main` whose commits change `.release`, the workflow tags the
pushed commit with the version, pushes the tag, and publishes the manual of
the release, in addition to `latest/`. A push that does not change `.release`
only publishes `latest/`.

- `./make_release.sh 2026.12.1` schedules a second release in a month.
- `./make_release.sh --force 2026.12` overrides an existing release: the
  workflow moves the tag `2026.12` to the pushed commit and replaces the
  published `2026.12/`.
- `./make_release.sh --cancel` cancels a release that is scheduled but not
  committed yet.
- To republish the manual of a release without changing it, run the workflow
  `publish-docs` by hand on the tag (GitHub: Actions > publish-docs > Run
  workflow, and choose the tag).

When the workflow cannot make a scheduled release (the version in `.release`
differs from `__version__`, or the release exists and `force` is not set), the
run fails with a message, after publishing `latest/`.

## Additional Resources

### Example Implementations

Study these well-documented implementations as templates:

- **Element**: `pyfem/elements/SmallStrainContinuum.py`
- **Material**: `pyfem/materials/PlaneStress.py`
- **Solver**: `pyfem/solvers/NonlinearSolver.py`
- **I/O Module**: `pyfem/io/GraphWriter.py`

### Utility Modules

Leverage existing utilities:

- `pyfem/util/shapeFunctions.py`: Shape function evaluation
- `pyfem/util/kinematics.py`: Kinematic transformations
- `pyfem/fem/Assembly.py`: Matrix assembly routines
- `pyfem/util/logger.py`: Logging functionality

### Developer Documentation

- [Developing Element Classes](elements_dev.md)
- [Developing Material Models](materials_dev.md)
- [Developing Solver Modules](solvers_dev.md)
- [Developing I/O Modules](io_dev.md)
- [The mesher and the Geometry page](mesher_dev.md)

## References

**Primary Reference**

*"Non-Linear Finite Element Analysis of Solids and Structures"*
by R. de Borst, M.A. Crisfield, J.J.C. Remmers and C.V. Verhoosel
John Wiley & Sons, 2012, ISBN 978-0470666449

**Additional References**

- Hughes, T.J.R. (2000). *The Finite Element Method*. Dover Publications.
- Belytschko, T., Liu, W.K., Moran, B. (2000). *Nonlinear Finite Elements for 
  Continua and Structures*. Wiley.
- Zienkiewicz, O.C., Taylor, R.L. (2000). *The Finite Element Method* (5th ed.). 
  Butterworth-Heinemann.

## Support and Contact

For questions about PyFEM development:

- GitHub Issues: https://github.com/jjcremmers/PyFEM/issues
- Email: Contact the PyFEM developers through the GitHub repository

When asking questions, please:

1. Provide a minimal example demonstrating the issue
2. Include PyFEM version and Python environment details
3. Reference specific sections of the developer guides
4. Show what you've already tried
