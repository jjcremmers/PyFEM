# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
from numpy import zeros, dot
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class SandwichCore( BaseMaterial ):

  def __init__ ( self, props ):

    #Call the BaseMaterial constructor
    BaseMaterial.__init__( self, props )

    if not hasattr( props , "factor" ):
      self.factor = 0.001

    if not hasattr( props , "G13" ):
      self.G13 = self.G

    if not hasattr( props , "G23" ):
      self.G23 = self.G

    self.H = zeros( (6,6) )

    self.H[0,0] = self.factor * self.E3
    self.H[1,1] = self.factor * self.E3
    self.H[2,2] = self.E3
    self.H[3,3] = self.factor * (self.G13 + self. G23)*0.5                               
    self.H[4,4] = self.G23                                  
    self.H[5,5] = self.G13    

    #Set the labels for the output data in this material model
    self.outLabels = [ "S11" , "S22" , "S33" , "S23" , "S13" , "S12" ]                             

  def getStress( self, deformation ):

    sigma = dot( self.H, deformation.eps )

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

  summary = "Linear-elastic material for the core of a sandwich panel, in 3D."

  # The parameters of the material block (see pyfem.util.parameters).
  parameters = (
    Parameter( "E3" , "float" , "Young's modulus in the thickness direction 3." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "G" , "float" , "Transverse shear modulus; the default of G13 and "
               "G23." , default = None ,
               default_text = "required unless G13 and G23 are given" ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "G13" , "float" , "Transverse shear modulus G13." ,
               default = None , default_text = "G" ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "G23" , "float" , "Transverse shear modulus G23." ,
               default = None , default_text = "G" ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "factor" , "float" , "Reduction factor of the in-plane normal and "
               "shear stiffness." , default = 0.001 ),
  )
