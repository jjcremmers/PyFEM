# RVE (Representative Volume Element)

The `RVE` model implements periodic boundary conditions for representative volume element analyses, commonly used in computational homogenization and multi-scale modeling of heterogeneous materials.

## Overview
- **Module type:** `RVE`

Representative Volume Elements (RVEs) are used to determine effective (homogenized) material properties of heterogeneous materials by analyzing a small representative sample with periodic microstructure. The RVE model enforces:
- Periodic displacement fields on opposite boundaries
- Prescribed macroscopic strain states
- Proper constraint coupling for homogenization

This enables the computation of effective material properties from microscale simulations.

## Theoretical Background
In computational homogenization, the macroscopic stress-strain relationship is derived from the microscopic response of an RVE subjected to periodic boundary conditions. The key principle is that:
1. **Macroscopic strain** $\bar{\boldsymbol{\varepsilon}}$ is prescribed
2. **Microscopic displacement** field $\mathbf{u}(\mathbf{x})$ is periodic
3. **Macroscopic stress** $\bar{\boldsymbol{\sigma}}$ is volume-averaged

For a rectangular RVE, periodic boundary conditions require:

(See documentation for further details)

## Parameters

The model is added to the list `models` of the input file, with a block of
its own:

```{pyfem-parameters} pyfem.models.RVE
```

`unitStrain` must have three values, $[\varepsilon_{xx}, \varepsilon_{yy},
\gamma_{xy}]$, with the engineering shear strain $\gamma_{xy}$; otherwise
the analysis stops with a `ValueError`. It is scaled by the load factor
$\lambda$ of the solver: the macroscopic strain is
$\bar{\boldsymbol{\varepsilon}} = \lambda\,\boldsymbol{\varepsilon}_1$, with
$\boldsymbol{\varepsilon}_1$ the value of `unitStrain`. With
`boundaryType = "Periodic"`, the bottom-left corner node is fixed, the other
corner nodes get the displacements of $\bar{\boldsymbol{\varepsilon}}$, and
the nodes on opposite sides are coupled. With `"Prescribed"`, every boundary
node at $(x, y)$ gets the displacement
$u_x = \bar\varepsilon_{xx}\,x + \tfrac{1}{2}\bar\gamma_{xy}\,y$,
$u_y = \bar\varepsilon_{yy}\,y + \tfrac{1}{2}\bar\gamma_{xy}\,x$. Another
value stops the analysis. The mesh must have the node groups `Left`,
`Right`, `Top` and `Bottom`. In the micro problem of a
[MicroModel](../materials/micromodel.md) material, the value of `unitStrain`
is replaced by the macroscopic strain increment (see
[Micro problem](#micromodel-micro-problem)).
