"""Grade the mesh of a plate away from its hole, and check the element sizes."""

import argparse
from pathlib import Path

import numpy as np

from pyfem.mesher import Model
from pyfem.mesher.mesh.sizes import element_sizes


def build(growth: float = 1.3) -> Model:
    """Return a plate where the elements grow away from the bore."""
    model = Model("GradedPlate", units="mm")
    plate = model.box(origin=(0, 0, 0), size=(100, 50, 10))
    tool = model.cylinder(origin=(50, 25, -1), axis=(0, 0, 12), radius=10)
    solid = model.subtract(plate, tool)
    model.element_group("Solid", solid)
    model.mesh.set_size(8)
    model.mesh.refine(solid.faces.inherited_from(tool), size=1, growth=growth)
    model.mesh.generate("Tet4")
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--growth", type=float, default=1.3)
    parser.add_argument("--output", type=Path, default=Path("."))
    arguments = parser.parse_args()

    graded = build(arguments.growth)
    mesh = graded.mesh.data
    sizes = element_sizes(mesh)
    centres = np.vstack([mesh.nodes[b.connectivity].mean(axis=1) for b in mesh.blocks])
    distance = np.hypot(centres[:, 0] - 50, centres[:, 1] - 25) - 10
    print("Distance to bore   Elements   Median size   Requested")
    for low, high in ((0, 1), (1, 2), (2, 5), (5, 10), (10, 20), (20, 40)):
        band = (distance >= low) & (distance < high)
        wanted = min(8, 1 + (arguments.growth - 1) * np.median(distance[band]))
        print(
            f"{low:5} to {high:2} mm {band.sum():13} {np.median(sizes[band]):10.2f} mm"
            f" {wanted:8.2f} mm"
        )
    print(graded.mesh.sizes())
    print(graded.export(arguments.output / "graded_plate.vtu"))
