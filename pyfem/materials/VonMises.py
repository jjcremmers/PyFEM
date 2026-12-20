# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseFailure import BaseFailure
from pyfem.materials.MatUtils    import vonMisesStress
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class VonMises( BaseFailure ):

  def __init__ ( self, props ):
    """Initialize the Von Mises failure criterion.

    Parameters
    ----------
    props : object
      Material property container with the allowable stress ``smax``.
    """

    BaseFailure.__init__( self, props )
    
    self.smax = props.smax

  def check( self, stress , deformation ):
    """Compute the Von Mises failure index for the current stress state.

    Parameters
    ----------
    stress : array_like
      Stress components at the evaluation point.
    deformation : array_like
      Deformation measures for the current state. This argument is accepted
      for interface consistency and is not used in the calculation.

    Returns
    -------
    float
      Ratio of the Von Mises equivalent stress to the allowable stress.
    """

    FI = vonMisesStress( stress ) / self.smax
    
    return FI

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters it reads from the material block in
  # the input file, with their kinds and defaults (see pyfem.util.parameters).
  # The analysis itself does not use them: a command-line-only version of
  # PyFEM can omit them, together with the import of Parameter.

  summary = "Failure criterion that compares the von Mises stress with an allowable stress."

  parameters = (
    Parameter( "smax" , "float" , "Allowable von Mises stress." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
  )
