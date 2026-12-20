# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
from numpy import zeros
from math  import exp 
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class PowerLawModeI( BaseMaterial ):

  def __init__ ( self, props ):

    #Call the BaseMaterial constructor
    BaseMaterial.__init__( self, props )

    self.deltan  = self.Gc / ( exp(1.0) * self.Tult )
    self.deltan2 = self.deltan *self.deltan
    self.deltan3 = self.deltan2*self.deltan

    self.outLabels = [ "Tn" , "Ts" ]

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------

  def getStress( self, deformation ):
 
   stress = zeros( 2 )
   tang   = zeros( (2,2) )

   jump = deformation.strain[0]

   stress[0] = self.Gc/self.deltan2*exp(-jump/self.deltan)*jump
   tang[0,0] = self.Gc/self.deltan2*exp(-jump/self.deltan)*(1.0-jump/self.deltan)

   self.outData = stress

   return stress,tang

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Exponential mode-I cohesive law for interface elements."

  # The parameters of the material block (see pyfem.util.parameters).
  parameters = (
    Parameter( "Tult" , "float" , "Peak normal traction." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "Gc" , "float" , "Fracture energy: the area under the "
               "traction-opening curve." ,
               minimum = 0.0 , open_minimum = True , unit = "energy/area" ),
  )
