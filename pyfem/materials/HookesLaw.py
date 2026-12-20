# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
import numpy as np
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class HookesLaw( BaseMaterial ):

  def __init__ ( self, props ):

    #Call the BaseMaterial constructor
    BaseMaterial.__init__( self, props )

    #Create the tangent matrix
    self.H = np.zeros( (1,1) )

    self.H[0,0] = self.E

  def getStress( self, deformation ):

    sigma = self.E * deformation.eps

    return sigma, self.H

  def getTangent( self , deformation ):
  
    return self.H

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "One-dimensional linear-elastic material; a template for new models."

  # The parameters of the material block (see pyfem.util.parameters).
  parameters = (
    Parameter( "E" , "float" , "Young's modulus." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
  )
