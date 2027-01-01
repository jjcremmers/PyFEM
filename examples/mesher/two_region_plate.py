"""Mesh a plate of two bonded materials with a hole, then enlarge the hole."""

import argparse
from pathlib import Path

from pyfem.mesher import Model

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("."))
    output = parser.parse_args().output

    model = Model("TwoRegionPlate", units="mm")
    plate = model.box(origin=(0, 0, 0), size=(100, 50, 10))
    tool = model.cylinder(origin=(50, 25, -1), axis=(0, 0, 12), radius=10)
    solid = model.subtract(plate, tool)
    left, right = model.partition(solid, x=50)

    model.element_group("Steel", left)
    model.element_group("Aluminium", right)
    model.node_group("Left", left.faces.at(x=0))
    model.node_group("Right", right.faces.at(x=100))
    model.node_group("Interface", left.faces.at(x=50))
    model.mesh.set_size(5)
    for half in (left, right):
        model.mesh.refine(half.faces.inherited_from(tool), size=1.5, distance=10)

    for radius in (10, 15):
        # The groups and the refinement follow the edited tool.
        model.edit(tool, radius=radius)
        model.mesh.generate(element="Tet4")
        print(model.export(output / f"two_region_r{radius}_dawn.dat", format="dawn"))
        print(model.export(output / f"two_region_r{radius}_pyfem.dat", format="pyfem"))
        print(model.export(output / f"two_region_r{radius}.vtu"))
