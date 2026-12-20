# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Reissner-Mindlin shell element implementation."""

from numpy import array, cross, eye, sum, zeros
from numpy.linalg import norm

from pyfem.elements.Composite import Laminate
from pyfem.util.matrixUtils import skew
from pyfem.util.shapeFunctions import getShapeData, getShapeQuad4
from pyfem.util.utilFunctions import one_minus_cos_over_x2, sin_over_x

from .Element import Element
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class


#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
class CurrentBasisData:
    """Container for the current shell basis vectors."""


#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
class KinematicOperatorData:
    """Container for the kinematic operators used in linearization."""


#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
class ReferenceBasisData:
    """Container for the reference shell basis vectors and mappings."""


#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
class ReissnerMindlinShell(Element):
    """Four-node Reissner-Mindlin shell element with layered laminate support."""

    dofTypes = ["u", "v", "w", "rx", "ry", "rz"]
    outputLabels = [
        "S11_top",
        "S22_top",
        "S12_top",
        "S13_top",
        "S23_top",
        "S11_bot",
        "S22_bot",
        "S12_bot",
        "S13_bot",
        "S23_bot",
    ]

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def __init__(self, elnodes, props):
        """Initialize the shell element and its laminate properties.

        :param elnodes: Element node numbers.
        :param props: Element property container with laminate and shell options.
        """
        super().__init__(elnodes, props)

        self.material = Laminate(props)
        self.family = "SHELL"

        self.tangentEps = 1.0e-7
        if hasattr(props, "tangentPerturbation"):
            self.tangentEps = props.tangentPerturbation

        self.zetaSample = array([-0.5773502691896257, 0.5773502691896257])
        self.zetaWeight = array([1.0, 1.0])

        self.drillingScale = 1.0e-6
        if hasattr(props, "drillingScale"):
            self.drillingScale = props.drillingScale

        self.reducedShearIntegration = True
        if hasattr(props, "reducedShearIntegration"):
            self.reducedShearIntegration = props.reducedShearIntegration

        self.inertia = self.material.getMassInertia()

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getTangentStiffness(self, elemdat):
        """Assemble the element internal force vector and tangent stiffness.

        :param elemdat: Element data object containing coordinates, state,
            internal force vector, and stiffness matrix.
        """
        rot = self.getElementRotation(elemdat.coords)
        transform = self.getElementTransformation(rot)
        local_coords = self.getLocalCoordinates(elemdat.coords, rot)
        local_state = self.toElementCoordinates(elemdat.state, transform)

        local_fint = zeros(elemdat.fint.shape)
        local_stiff = zeros(shape=elemdat.stiff.shape)

        self.assembleElement(
            local_coords,
            local_state,
            local_fint,
            local_stiff,
        )
        self.addDrillingContribution(local_stiff, local_fint, local_coords, local_state)
        if hasattr(self, "globdat"):
            self.appendShellOutput(local_coords, local_state)

        elemdat.fint[:] = self.toGlobalCoordinates(local_fint, transform)
        elemdat.stiff[:, :] = self.toGlobalCoordinates(local_stiff, transform)
        elemdat.stiff[:, :] = 0.5 * (elemdat.stiff + elemdat.stiff.T)

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getInternalForce(self, elemdat):
        """Compute the element internal force vector.

        :param elemdat: Element data object containing coordinates, state, and
            the internal force vector to update.
        """
        rot = self.getElementRotation(elemdat.coords)
        transform = self.getElementTransformation(rot)
        local_coords = self.getLocalCoordinates(elemdat.coords, rot)
        local_state = self.toElementCoordinates(elemdat.state, transform)
        local_fint = self.getLocalInternalForce(local_coords, local_state)
        if hasattr(self, "globdat"):
            self.appendShellOutput(local_coords, local_state)

        elemdat.fint = self.toGlobalCoordinates(local_fint, transform)

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getMassMatrix(self, elemdat):
        """Assemble the consistent and lumped element mass matrices.

        :param elemdat: Element data object containing coordinates and receiving
            the mass and lumped mass entries.
        """
        s_data = self.getShapeData()

        n_nel = elemdat.coords.shape[0]
        n_dof = len(self.dofTypes) * n_nel

        mass = zeros(shape=(n_dof, n_dof))

        for shape_data in s_data:
            weight = self.getShapeWeight(elemdat.coords, shape_data)
            for i_nod in range(n_nel):
                for j_nod in range(n_nel):
                    shp = shape_data.h[i_nod] * shape_data.h[j_nod] * weight

                    for k in range(3):
                        mass[6 * i_nod + k, 6 * j_nod + k] += self.inertia[0] * shp

                    for k in range(3, 6):
                        mass[6 * i_nod + k, 6 * j_nod + k] += self.inertia[2] * shp

        elemdat.mass = mass
        elemdat.lumped = sum(mass)

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getLocalInternalForce(self, coords, state):
        """Return the local internal force vector for the given state.

        :param coords: Element nodal coordinates in the local shell frame.
        :param state: Element state vector in the local shell frame.
        :returns: Local internal force vector.
        """
        n_nel = coords.shape[0]
        fint = zeros(len(self.dofTypes) * n_nel)

        self.assembleElement(coords, state, fint, None)
        self.addDrillingContribution(None, fint, coords, state)

        return fint

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def assembleElement(self, coords, state, fint, stiff):
        """Assemble local element vectors and matrices following the Dawn formulation.

        :param coords: Element nodal coordinates in the local shell frame.
        :param state: Element state vector in the local shell frame.
        :param fint: Local internal force vector to assemble into.
        :param stiff: Local stiffness matrix to assemble into, or ``None`` when
            only the internal force is required.
        """
        s_data = self.getShapeData()
        shear_point = self.getReducedShearPoint()
        node_directors = self.getReferenceDirectors(coords)

        n_dof = len(self.dofTypes) * coords.shape[0]

        if stiff is not None:
            stiff[:, :] = 0.0

        fint[:] = 0.0

        for i_lay, (layer, zeta_data) in enumerate(self.iterateLayers()):
            c_mat = self.getLayerMatrix(layer)

            for shape_data in s_data:
                surf_weight = self.getShapeWeight(coords, shape_data)
                ref = self.getReferenceBasis(coords, node_directors, shape_data)

                for zeta, thick_weight in zeta_data:
                    weight = surf_weight * thick_weight
                    cur = self.getCurrentBasis(
                        coords,
                        node_directors,
                        ref,
                        shape_data,
                        state,
                        zeta,
                    )
                    op = self.getKinematicOperators(
                        shape_data,
                        ref,
                        cur,
                        state,
                        node_directors,
                        zeta,
                    )
                    strain = self.getStrainFromBasis(cur)
                    stress = zeros(5)

                    if self.reducedShearIntegration:
                        stress[:3] = c_mat[:3, :3] @ strain[:3]
                    else:
                        stress[:] = c_mat @ strain

                    fint += op.B.T @ stress * weight

                    if stiff is not None:
                        if self.reducedShearIntegration:
                            stiff += (
                                op.B[:3, :].T @ (c_mat[:3, :3] @ op.B[:3, :])
                                + self.getGeometricStiffness(op, stress, n_dof)
                            ) * weight
                        else:
                            stiff += (
                                op.B.T @ (c_mat @ op.B)
                                + self.getGeometricStiffness(op, stress, n_dof)
                            ) * weight

            if self.reducedShearIntegration:
                shear_zeta = 0.5 * (layer.z0 + layer.z1)
                shear_weight = self.getShapeWeight(coords, shear_point) * 0.5 * (
                    layer.z1 - layer.z0
                )
                shear_ref = self.getReferenceBasis(coords, node_directors, shear_point)
                shear_cur = self.getCurrentBasis(
                    coords,
                    node_directors,
                    shear_ref,
                    shear_point,
                    state,
                    shear_zeta,
                )
                shear_op = self.getKinematicOperators(
                    shear_point,
                    shear_ref,
                    shear_cur,
                    state,
                    node_directors,
                    shear_zeta,
                )
                shear_strain = self.getStrainFromBasis(shear_cur)
                shear_stress = zeros(5)
                shear_stress[3:] = c_mat[3:, 3:] @ shear_strain[3:]

                fint += shear_op.B.T @ shear_stress * shear_weight

                if stiff is not None:
                    stiff += (
                        shear_op.B[3:, :].T @ (c_mat[3:, 3:] @ shear_op.B[3:, :])
                        + self.getGeometricStiffness(shear_op, shear_stress, n_dof)
                    ) * shear_weight

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getStrainVector(self, coords, nodeDirectors, ref, shapeData, state, zeta):
        """Compute the generalized strain vector at a thickness coordinate.

        :param coords: Element nodal coordinates in the local shell frame.
        :param nodeDirectors: Reference director vector at each node.
        :param ref: Reference shell basis data at the integration point.
        :param shapeData: Shape-function data at the integration point.
        :param state: Element state vector in the local shell frame.
        :param zeta: Through-thickness coordinate.
        :returns: Generalized shell strain vector.
        """
        cur = self.getCurrentBasis(
            coords,
            nodeDirectors,
            ref,
            shapeData,
            state,
            zeta,
        )
        return self.getStrainFromBasis(cur)

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getStrainFromBasis(self, cur):
        """Build the generalized shell strain vector from basis vectors.

        :param cur: Current shell basis data.
        :returns: Generalized shell strain vector.
        """
        strain = zeros(5)

        strain[0] = 0.5 * ((cur.a1 @ cur.a1) - 1.0)
        strain[1] = 0.5 * ((cur.a2 @ cur.a2) - 1.0)
        strain[2] = cur.a1 @ cur.a2
        strain[3] = cur.a1 @ cur.d
        strain[4] = cur.a2 @ cur.d

        return strain

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getCurrentBasis(self, coords, nodeDirectors, ref, shapeData, state, zeta):
        """Construct the current covariant basis vectors and director.

        :param coords: Element nodal coordinates in the local shell frame.
        :param nodeDirectors: Reference director vector at each node.
        :param ref: Reference shell basis data at the integration point.
        :param shapeData: Shape-function data at the integration point.
        :param state: Element state vector in the local shell frame.
        :param zeta: Through-thickness coordinate.
        :returns: Current shell basis data.
        """
        cur = CurrentBasisData()

        g1 = zeros(3)
        g2 = zeros(3)
        dd1 = zeros(3)
        dd2 = zeros(3)
        dvec = zeros(3)

        for i_nod in range(len(shapeData.h)):
            base = 6 * i_nod

            x_vec = coords[i_nod, :] + state[base : base + 3]
            director = self.getDirector(
                state[base + 3 : base + 6],
                nodeDirectors[i_nod],
            )

            g1 += shapeData.dhdxi[i_nod, 0] * x_vec
            g2 += shapeData.dhdxi[i_nod, 1] * x_vec
            dd1 += shapeData.dhdxi[i_nod, 0] * director
            dd2 += shapeData.dhdxi[i_nod, 1] * director
            dvec += shapeData.h[i_nod] * director

        g1 += zeta * dd1
        g2 += zeta * dd2

        cur.a1 = ref.c1[0] * g1 + ref.c1[1] * g2
        cur.a2 = ref.c2[0] * g1 + ref.c2[1] * g2
        cur.d = dvec

        return cur

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getKinematicOperators(
        self,
        shapeData,
        ref,
        cur,
        state,
        nodeDirectors,
        zeta,
    ):
        """Build the linearized kinematic operators for the shell element.

        :param shapeData: Shape-function data at the integration point.
        :param ref: Reference shell basis data at the integration point.
        :param cur: Current shell basis data at the integration point.
        :param state: Element state vector in the local shell frame.
        :param nodeDirectors: Reference director vector at each node.
        :param zeta: Through-thickness coordinate.
        :returns: Kinematic operator data containing strain-displacement and
            geometric linearization matrices.
        """
        n_nel = len(shapeData.h)
        n_dof = 6 * n_nel

        op = KinematicOperatorData()
        op.B = zeros(shape=(5, n_dof))
        op.A1 = []
        op.A2 = []
        op.D = []

        for i_nod in range(n_nel):
            base = 6 * i_nod

            dmat = self.getDirectorJacobian(
                state[base + 3 : base + 6],
                nodeDirectors[i_nod],
            )

            alpha1 = (
                ref.c1[0] * shapeData.dhdxi[i_nod, 0]
                + ref.c1[1] * shapeData.dhdxi[i_nod, 1]
            )
            alpha2 = (
                ref.c2[0] * shapeData.dhdxi[i_nod, 0]
                + ref.c2[1] * shapeData.dhdxi[i_nod, 1]
            )

            a1_mat = zeros(shape=(3, 6))
            a2_mat = zeros(shape=(3, 6))
            d_mat = zeros(shape=(3, 6))

            a1_mat[:, 0:3] = alpha1 * eye(3)
            a2_mat[:, 0:3] = alpha2 * eye(3)

            a1_mat[:, 3:6] = zeta * alpha1 * dmat
            a2_mat[:, 3:6] = zeta * alpha2 * dmat
            d_mat[:, 3:6] = shapeData.h[i_nod] * dmat

            op.A1.append(a1_mat)
            op.A2.append(a2_mat)
            op.D.append(d_mat)

            op.B[0, base : base + 6] = cur.a1 @ a1_mat
            op.B[1, base : base + 6] = cur.a2 @ a2_mat
            op.B[2, base : base + 6] = (cur.a2 @ a1_mat) + (cur.a1 @ a2_mat)
            op.B[3, base : base + 6] = (cur.d @ a1_mat) + (cur.a1 @ d_mat)
            op.B[4, base : base + 6] = (cur.d @ a2_mat) + (cur.a2 @ d_mat)

        return op

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getGeometricStiffness(self, op, stress, nDof):
        """Assemble the stress-dependent geometric stiffness contribution.

        :param op: Kinematic operator data.
        :param stress: Generalized shell stress vector.
        :param nDof: Number of element degrees of freedom.
        :returns: Geometric stiffness matrix.
        """
        stiff = zeros(shape=(nDof, nDof))

        for i_nod in range(len(op.A1)):
            i_base = 6 * i_nod
            for j_nod in range(len(op.A1)):
                j_base = 6 * j_nod

                block = stress[0] * (op.A1[i_nod].T @ op.A1[j_nod])
                block += stress[1] * (op.A2[i_nod].T @ op.A2[j_nod])
                block += stress[2] * (
                    (op.A1[i_nod].T @ op.A2[j_nod])
                    + (op.A2[i_nod].T @ op.A1[j_nod])
                )
                block += stress[3] * (
                    (op.A1[i_nod].T @ op.D[j_nod])
                    + (op.D[i_nod].T @ op.A1[j_nod])
                )
                block += stress[4] * (
                    (op.A2[i_nod].T @ op.D[j_nod])
                    + (op.D[i_nod].T @ op.A2[j_nod])
                )

                stiff[i_base : i_base + 6, j_base : j_base + 6] += block

        return stiff

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def addDrillingContribution(self, stiff, fint, coords, state):
        """Add the artificial drilling stiffness and corresponding forces.

        :param stiff: Local stiffness matrix to update, or ``None`` when only
            forces are assembled.
        :param fint: Local internal force vector to update.
        :param coords: Element nodal coordinates in the local shell frame.
        :param state: Element state vector in the local shell frame.
        """
        area = self.getArea(coords)
        c_mem = max(1.0, self.getMembraneStiffnessScale())
        k_drill = self.drillingScale * area * c_mem

        for i_nod in range(coords.shape[0]):
            fint[6 * i_nod + 5] += k_drill * state[6 * i_nod + 5]
            if stiff is not None:
                stiff[6 * i_nod + 5, 6 * i_nod + 5] += k_drill

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getMembraneStiffnessScale(self):
        """Return a scalar measure of the membrane stiffness level.

        :returns: Membrane stiffness scale used for drilling stabilization.
        """
        scale = 0.0
        for layer in self.material.layers:
            c_mat = self.getLayerMatrix(layer)
            scale += layer.thick * (
                abs(c_mat[0, 0]) + abs(c_mat[1, 1]) + 2.0 * abs(c_mat[2, 2])
            )
        return max(1.0, scale)

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def iterateLayers(self):
        """Yield layer data together with through-thickness integration points.

        :yields: Tuples containing a laminate layer and its thickness integration
            data.
        """
        for i_lay, layer in enumerate(self.material.layers):
            z0 = self.material.h[i_lay]
            z1 = self.material.h[i_lay + 1]
            layer.z0 = z0
            layer.z1 = z1
            zdat = []

            for xi, weight in zip(self.zetaSample, self.zetaWeight):
                zeta = 0.5 * (z0 + z1) + 0.5 * (z1 - z0) * xi
                zdat.append((zeta, 0.5 * (z1 - z0) * weight))

            yield layer, zdat

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getLayerMatrix(self, layer):
        """Return the constitutive matrix for a laminate layer.

        :param layer: Laminate layer data.
        :returns: Five-component shell constitutive matrix.
        """
        name = layer.mat
        theta = layer.theta

        c_mat = zeros(shape=(5, 5))
        c_mat[:3, :3] = self.material.materials[name].getQbar(theta)
        c_mat[3:, 3:] = (
            self.material.shearCorr
            * self.material.materials[name].getQshearbar(theta)
        )

        return c_mat

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getDirector(self, rot, d0):
        """Rotate a reference director using the nodal rotation vector.

        :param rot: Nodal rotation vector.
        :param d0: Reference director vector.
        :returns: Rotated director vector.
        """
        theta = norm(rot)

        if theta < 1.0e-14:
            return d0.copy()

        axis = rot / theta
        ax = skew(axis)

        rotation = eye(3)
        rotation += sin_over_x(theta) * theta * ax
        rotation += one_minus_cos_over_x2(theta) * theta * theta * (ax @ ax)

        return rotation @ d0

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getDirectorJacobian(self, rot, d0):
        """Compute the director derivative with respect to the rotation vector.

        :param rot: Nodal rotation vector.
        :param d0: Reference director vector.
        :returns: Director derivative with respect to nodal rotations.
        """
        jac = zeros(shape=(3, 3))

        for i_dir in range(3):
            h_val = self.getPerturbation(rot[i_dir])
            drot = zeros(3)
            drot[i_dir] = h_val

            d_plus = self.getDirector(rot + drot, d0)
            d_min = self.getDirector(rot - drot, d0)

            jac[:, i_dir] = (d_plus - d_min) / (2.0 * h_val)

        return jac

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getShapeData(self):
        """Return parent-domain quadrature and shape-function data for Quad4 shells.

        :returns: Shape-function data for the standard Quad4 integration rule.
        """
        return getShapeData(elemType="Quad4")

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getReducedShearPoint(self):
        """Return the central integration point used for selective shear integration.

        :returns: Quad4 shape-function data at the element center.
        """
        shape_data = getShapeQuad4(array([0.0, 0.0]))
        shape_data.weight = 4.0
        return shape_data

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getShapeWeight(self, coords, shapeData):
        """Return the weighted midsurface Jacobian at a parent-domain integration point.

        :param coords: Element nodal coordinates.
        :param shapeData: Shape-function data at the integration point.
        :returns: Weighted midsurface Jacobian.
        """
        g1_vec = coords.T @ shapeData.dhdxi[:, 0]
        g2_vec = coords.T @ shapeData.dhdxi[:, 1]
        return norm(cross(g1_vec, g2_vec)) * shapeData.weight

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def checkElementShape(self, coords):
        """Validate the currently supported shell interpolation.

        :param coords: Element nodal coordinates.
        :raises NotImplementedError: If the element is not a Quad4 shell.
        """
        if coords.shape[0] != 4:
            raise NotImplementedError(
                "ReissnerMindlinShell currently only supports Quad4 elements."
            )

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getPerturbation(self, value):
        """Return a finite-difference perturbation scaled to the local magnitude.

        :param value: Value used to scale the perturbation.
        :returns: Finite-difference perturbation size.
        """
        scale = max(1.0, abs(value), self.material.thick)
        return self.tangentEps * scale

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getReferenceDirectors(self, coords):
        """Construct reference directors at the shell nodes.

        :param coords: Element nodal coordinates.
        :returns: Reference director vector at each node.
        """
        self.checkElementShape(coords)
        node_xi = [
            array([-1.0, -1.0]),
            array([1.0, -1.0]),
            array([1.0, 1.0]),
            array([-1.0, 1.0]),
        ]

        dirs = zeros(shape=(coords.shape[0], 3))

        for i_nod, xi_vec in enumerate(node_xi):
            sdat = getShapeQuad4(xi_vec)
            g1_vec = coords.T @ sdat.dhdxi[:, 0]
            g2_vec = coords.T @ sdat.dhdxi[:, 1]
            dirs[i_nod, :] = self.unit(cross(g1_vec, g2_vec))

        return dirs

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getReferenceBasis(self, coords, nodeDirectors, shapeData):
        """Construct the reference basis and local in-plane mapping tensors.

        :param coords: Element nodal coordinates.
        :param nodeDirectors: Reference director vector at each node.
        :param shapeData: Shape-function data at the integration point.
        :returns: Reference shell basis data.
        :raises RuntimeError: If the shell metric is degenerated.
        """
        ref = ReferenceBasisData()

        g1_vec = coords.T @ shapeData.dhdxi[:, 0]
        g2_vec = coords.T @ shapeData.dhdxi[:, 1]

        g_cov = zeros(shape=(2, 2))
        g_cov[0, 0] = g1_vec @ g1_vec
        g_cov[0, 1] = g1_vec @ g2_vec
        g_cov[1, 0] = g_cov[0, 1]
        g_cov[1, 1] = g2_vec @ g2_vec

        det_g = g_cov[0, 0] * g_cov[1, 1] - g_cov[0, 1] * g_cov[1, 0]
        if abs(det_g) < 1.0e-14:
            raise RuntimeError("Degenerated shell metric.")

        g_inv = zeros(shape=(2, 2))
        g_inv[0, 0] = g_cov[1, 1] / det_g
        g_inv[0, 1] = -g_cov[0, 1] / det_g
        g_inv[1, 0] = -g_cov[1, 0] / det_g
        g_inv[1, 1] = g_cov[0, 0] / det_g

        g_sup1 = g_inv[0, 0] * g1_vec + g_inv[0, 1] * g2_vec
        g_sup2 = g_inv[1, 0] * g1_vec + g_inv[1, 1] * g2_vec

        ref.e3 = self.unit(nodeDirectors.T @ shapeData.h)

        tmp = g1_vec - (g1_vec @ ref.e3) * ref.e3
        if norm(tmp) < 1.0e-14:
            tmp = g2_vec - (g2_vec @ ref.e3) * ref.e3

        ref.e1 = self.unit(tmp)
        ref.e2 = self.unit(cross(ref.e3, ref.e1))
        ref.e1 = self.unit(cross(ref.e2, ref.e3))

        ref.c1 = array([ref.e1 @ g_sup1, ref.e1 @ g_sup2])
        ref.c2 = array([ref.e2 @ g_sup1, ref.e2 @ g_sup2])

        return ref

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getArea(self, coords):
        """Compute the shell area from two triangular sub-surfaces.

        :param coords: Element nodal coordinates.
        :returns: Approximate shell midsurface area.
        """
        return 0.5 * norm(cross(coords[1] - coords[0], coords[3] - coords[0])) + 0.5 * norm(
            cross(coords[2] - coords[1], coords[3] - coords[1])
        )

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getElementRotation(self, coords):
        """Build the local shell triad used by the Dawn implementation.

        :param coords: Element nodal coordinates.
        :returns: Element rotation matrix from local to global basis vectors.
        """
        self.checkElementShape(coords)
        shear_point = self.getReducedShearPoint()
        node_directors = self.getReferenceDirectors(coords)
        ref = self.getReferenceBasis(coords, node_directors, shear_point)

        rot = zeros(shape=(3, 3))
        rot[0, :] = ref.e1
        rot[1, :] = ref.e2
        rot[2, :] = ref.e3

        return rot

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getElementTransformation(self, rot):
        """Return the block transformation from global to element coordinates.

        :param rot: Element rotation matrix.
        :returns: Element block transformation matrix.
        """
        transform = zeros(shape=(24, 24))

        for i_nod in range(4):
            base = 6 * i_nod
            transform[base : base + 3, base : base + 3] = rot
            transform[base + 3 : base + 6, base + 3 : base + 6] = rot

        return transform

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getLocalCoordinates(self, coords, rot):
        """Transform nodal coordinates to the local shell frame.

        :param coords: Element nodal coordinates in the global frame.
        :param rot: Element rotation matrix.
        :returns: Element nodal coordinates in the local shell frame.
        """
        return coords @ rot.T

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def toElementCoordinates(self, data, transform):
        """Transform a vector or matrix from global to local element coordinates.

        :param data: Vector or matrix in global coordinates.
        :param transform: Element block transformation matrix.
        :returns: Data transformed to element coordinates.
        :raises NotImplementedError: If ``data`` is neither a vector nor a matrix.
        """
        if len(data.shape) == 1:
            return transform @ data
        if len(data.shape) == 2:
            return transform @ data @ transform.T
        raise NotImplementedError("Unsupported data rank for shell transformation.")

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def toGlobalCoordinates(self, data, transform):
        """Transform a vector or matrix from local to global element coordinates.

        :param data: Vector or matrix in element coordinates.
        :param transform: Element block transformation matrix.
        :returns: Data transformed to global coordinates.
        :raises NotImplementedError: If ``data`` is neither a vector nor a matrix.
        """
        if len(data.shape) == 1:
            return transform.T @ data
        if len(data.shape) == 2:
            return transform.T @ data @ transform
        raise NotImplementedError("Unsupported data rank for shell transformation.")

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def unit(self, a_vec):
        """Return a unit vector in the direction of the input vector.

        :param a_vec: Input vector.
        :returns: Unit vector in the input direction.
        :raises RuntimeError: If the input vector has near-zero length.
        """
        a_len = norm(a_vec)
        if a_len < 1.0e-14:
            raise RuntimeError("Zero-length vector encountered in shell basis construction.")

        return a_vec / a_len

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def getStress(self, coords, state, shapeData, zeta):
        """Evaluate the shell stress vector at an exact through-thickness location.

        :param coords: Element nodal coordinates in the local shell frame.
        :param state: Element state vector in the local shell frame.
        :param shapeData: Shape-function data at the sample point.
        :param zeta: Through-thickness coordinate.
        :returns: Generalized shell stress vector.
        """
        node_directors = self.getReferenceDirectors(coords)
        ref = self.getReferenceBasis(coords, node_directors, shapeData)
        cur = self.getCurrentBasis(coords, node_directors, ref, shapeData, state, zeta)
        strain = self.getStrainFromBasis(cur)
        stress = zeros(5)

        if len(self.material.layers) == 0:
            return stress

        i_lay = 0
        while i_lay < len(self.material.layers):
            if zeta <= self.material.layers[i_lay].z1 + 1.0e-12:
                break
            i_lay += 1

        if i_lay >= len(self.material.layers):
            i_lay = len(self.material.layers) - 1

        c_mat = self.getLayerMatrix(self.material.layers[i_lay])
        stress[:] = c_mat @ strain
        return stress

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
    def appendShellOutput(self, coords, state):
        """Store Dawn-style top and bottom surface stresses at the shell nodes.

        :param coords: Element nodal coordinates in the local shell frame.
        :param state: Element state vector in the local shell frame.
        """
        sample_points = (
            getShapeQuad4(array([-1.0, -1.0])),
            getShapeQuad4(array([1.0, -1.0])),
            getShapeQuad4(array([1.0, 1.0])),
            getShapeQuad4(array([-1.0, 1.0])),
        )

        z_top = 0.5 * self.material.thick
        z_bot = -0.5 * self.material.thick
        data = zeros((4, 10))

        for i_sam, shape_data in enumerate(sample_points):
            top_stress = self.getStress(coords, state, shape_data, z_top)
            bot_stress = self.getStress(coords, state, shape_data, z_bot)

            data[i_sam, 0:5] = top_stress
            data[i_sam, 5:10] = bot_stress

        self.appendNodalOutput(self.outputLabels, data)

    # -- for the GUI --------------------------------------------------------
    # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
    # one-line summary and the parameters of its block in the input file,
    # with their kinds and defaults (see pyfem.util.parameters). The analysis
    # itself does not use them: a command-line-only version of PyFEM can omit
    # them, together with the import of Parameter.

    summary = "Four-node, geometrically non-linear Reissner-Mindlin shell; one layer or a laminate."

    # The keys that the element reads from a material block (as in Plate);
    # the block has no type.
    _material_keys = (
        Parameter( "E" , "float" , "Young's modulus, or [E1, E2]; used when E1 is "
                   "not given." , default = None , default_text = "required without E1" ),
        Parameter( "E1" , "float" , "Young's modulus in the fibre direction." ,
                   default = None , default_text = "E" ),
        Parameter( "E2" , "float" , "Young's modulus across the fibres; read with E1." ,
                   default = None , default_text = "required with E1" ),
        Parameter( "nu" , "float" , "Poisson's ratio; used when nu12 is not given." ,
                   default = None , default_text = "required without nu12" ),
        Parameter( "nu12" , "float" , "Major Poisson's ratio." ,
                   default = None , default_text = "nu" ),
        Parameter( "G12" , "float" , "In-plane shear modulus." ,
                   default = None , default_text = "E1 / (2 (1 + nu12))" ),
        Parameter( "G13" , "float" , "Transverse shear modulus in the 1-3 plane." ,
                   default = None , default_text = "G12" ),
        Parameter( "G23" , "float" , "Transverse shear modulus in the 2-3 plane." ,
                   default = None , default_text = "G12" ),
        Parameter( "rho" , "float" , "Mass density; needed also in a static analysis." ,
                   minimum = 0.0 ),
    )

    # The parameters of the element group (see pyfem.util.parameters).
    parameters = (
        Parameter( "material" , "block" , "Material of a single-layer shell; the "
                   "element reads its keys itself, the block has no type." ,
                   default = None , default_text = "required without layers" ,
                   fields = _material_keys ),
        Parameter( "thickness" , "float" , "Thickness of a single-layer shell." ,
                   default = None , default_text = "required without layers" ,
                   minimum = 0.0 , open_minimum = True , unit = "length" ),
        Parameter( "theta" , "float" , "Material angle of a single-layer shell, about "
                   "the director from the local e1 axis (along the first element "
                   "direction xi); not used with layers." ,
                   default = 0.0 , unit = "degrees" ),
        Parameter( "materials" , "list" , "Names of the material blocks of a "
                   "laminate, given in this block with the keys of material." ,
                   default = None , default_text = "required with layers" ,
                   fields = _material_keys ),
        Parameter( "layers" , "list" , "Names of the layer blocks, bottom to top, "
                   "given in this block; each has material (a name in materials), "
                   "thickness and theta. Selects the laminate input." ,
                   default = None ),
        Parameter( "shearCorrection" , "float" , "Transverse shear correction factor." ,
                   default = 5.0 / 6.0 , default_text = "5/6" ),
        Parameter( "tangentPerturbation" , "float" , "Relative perturbation for "
                   "the finite-difference director Jacobian." , default = 1.0e-7 ),
        Parameter( "drillingScale" , "float" , "Scale of the stabilisation "
                   "stiffness of the drilling rotation." , default = 1.0e-6 ),
        Parameter( "reducedShearIntegration" , "bool" , "Integrate the transverse "
                   "shear terms with one point (selective reduced integration)." ,
                   default = True ),
    )
