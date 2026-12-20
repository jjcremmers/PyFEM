# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class
from numpy import zeros, dot

class PlaneStress( BaseMaterial ):

  def __init__ ( self, props ):

    BaseMaterial.__init__( self, props )

    self.H = zeros( (3,3) )

    self.H[0,0] = self.E/(1.-self.nu*self.nu)
    self.H[0,1] = self.H[0,0]*self.nu
    self.H[1,0] = self.H[0,1]
    self.H[1,1] = self.H[0,0]
    self.H[2,2] = self.E/(2.0*(1.0+self.nu))

    self.outLabels = [ "S11" , "S22" , "S12" ]

  def getStress( self, deformation ):
    
    sigma = dot( self.H, deformation.strain )

    self.outData = sigma
    
    return sigma, self.H

  def getTangent( self ):
  
    return self.H

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Linear elastic, isotropic material in plane stress."

  # The parameters of the material block (see pyfem.util.parameters).
  parameters = (
    Parameter( "E" , "float" , "Young's modulus." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "nu" , "float" , "Poisson's ratio." ,
               minimum = -1.0 , maximum = 0.5 , open_minimum = True ),
  )
