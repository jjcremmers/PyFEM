# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Run an exported mesh in Dawn or PyFEM and return the nodal results."""

import importlib
import subprocess
import xml.etree.ElementTree as ET

import numpy as np

from pyfem.mesher.io.export import export

YOUNG, POISSON = 1000.0, 0.3
STRESSES = ("S11", "S22", "S33", "S23", "S13", "S12")

DAWN_PRO = """
input = {{ file = "case.dat"; }};
model =
{{
  type = "Matrix";
  matrix.type = "Sparse";
  matrix.symmetric = true;
  model = {{ type = "Multi"; models = [ {names} ]; {models} }};
}};
modules = [ "solv", "vtk" ];
solv =
{{
  type = "{solver}";
  constrainer = {{ type = "Point"; mode = "Filter"; }};
  matrix.type = "Sparse";
  solver = {{ type = "LU"; }};
  {steps}
}};
vtk = {{ type = "VTKWriter"; prefix = "case"; format = "ascii"; }};
"""

# This also defines the load case "mainLoad", which every load must refer to.
DAWN_STEPS = 'loadFactor = "t"; deltat = 1.0; endTime = 1.0; fixedStep = true;'

DAWN_MODEL = """
{name} =
{{
  type = "SmallStrainCont";
  elements = "{name}";
  Material = "Mat";
  Mat = {{ type = "Isotropic"; Emod = {young}; Pois = {poisson}; }};
}};
"""

PYFEM_PRO = """
input = "case.dat";
{models}
solver = {{ type = "LinearSolver"; }};
"""

PYFEM_MODEL = """
{name} =
{{
  type = "SmallStrainContinuum";
  material = {{ type = "Isotropic"; E = {young}; nu = {poisson}; }};
}};
"""


# Both solvers name this model the same.
LOAD_MODEL = """
{name} = {{ type = "DistributedLoad"; elements = "{name}"; {load}; }};
"""


def _pro(template, model, materials, loads):
    """Fill in a solver input.

    ``materials`` is {element group: (Young, Poisson)} and ``loads`` is
    {surface group: parameter}.
    """
    loads = loads or {}
    materials = materials or {"Solid": (YOUNG, POISSON)}
    models = "".join(
        model.format(name=name, young=young, poisson=poisson)
        for name, (young, poisson) in materials.items()
    )
    models += "".join(LOAD_MODEL.format(name=n, load=load) for n, load in loads.items())
    names = ", ".join(f'"{name}"' for name in [*materials, *loads])
    solver, steps = ("LinearSolver", DAWN_STEPS) if loads else ("NonlinearModule", "")
    return template.format(names=names, models=models, solver=solver, steps=steps)


def _prepare(folder, mesh, format, pro, dofs, constraints):
    """Export a mesh and add (axis, node or group, value) constraints."""
    export(folder / "case.dat", mesh, format)
    with open(folder / "case.dat", "a") as file:
        file.write("\n<NodeConstraints>\n")
        for axis, target, value in constraints:
            file.write(f"  {dofs[axis]}[{target}] = {float(value)!r};\n")
        file.write("</NodeConstraints>\n")
    (folder / "case.pro").write_text(pro)


def run_dawn(executable, folder, mesh, constraints, materials=None, loads=None):
    """Return displacements (n, 3) and stresses (n, 6) from Dawn."""
    pro = _pro(DAWN_PRO, DAWN_MODEL, materials, loads)
    _prepare(folder, mesh, "dawn", pro, ("dx", "dy", "dz"), constraints)
    result = subprocess.run(
        [executable, "case.pro"], cwd=folder, capture_output=True, text=True, timeout=60
    )
    output = folder / "case_t1.vtu"
    assert result.returncode == 0 and output.is_file(), (
        result.stdout[-3000:] + result.stderr[-3000:]
    )
    fields = {
        array.get("Name"): np.array(array.text.split(), dtype=float)
        for array in ET.parse(output).iterfind(".//PointData/DataArray")
    }
    stress = np.column_stack([fields[name] for name in STRESSES])
    return fields["displacement"].reshape(-1, 3), stress


def run_pyfem(folder, mesh, constraints, monkeypatch, materials=None, loads=None):
    """Return displacements (n, 3) and stresses (n, 6) from PyFEM."""
    pro = _pro(PYFEM_PRO, PYFEM_MODEL, materials, loads)
    _prepare(folder, mesh, "pyfem", pro, ("u", "v", "w"), constraints)
    monkeypatch.chdir(folder)
    api = importlib.import_module("pyfem.core.api")
    globdat = api.run("case.pro")["globdat"]
    nodes = list(range(mesh.n_nodes))
    displacement = np.column_stack(
        [globdat.state[globdat.dofs.getForTypes(nodes, [dof])] for dof in "uvw"]
    )
    stress = np.column_stack([globdat.getData(name, nodes) for name in STRESSES])
    return displacement, stress
