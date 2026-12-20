# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseFailure import BaseFailure
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class MaxStress( BaseFailure ):

  def __init__ ( self, props ):

    BaseFailure.__init__( self, props )
    
    self.Xt = props.Xt
    self.Xc = props.Xc
    self.Yt = props.Yt
    self.Yc = props.Yc
    self.S  = props.S
    
  def check( self, stress , deformation ):

    FI = 0.
    
    if stress[0] > 0.:
      FI = stress[0]/self.Xt
    else:
      FI = stress[0]/-self.Xc
   
    if stress[1] > 0.:
      FI = max( stress[1]/self.Yt , FI )
    else:
      FI = max( stress[1]/-self.Yc , FI )

    if len(stress) == 3:  
      FI = max( abs( stress[2] / self.S ) , FI )
    else:
      FI = max( abs( stress[5] / self.S ) , FI )

    return FI

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters it reads from the material block in
  # the input file, with their kinds and defaults (see pyfem.util.parameters).
  # The analysis itself does not use them: a command-line-only version of
  # PyFEM can omit them, together with the import of Parameter.

  summary = "Maximum stress failure criterion for orthotropic materials."

  parameters = (
    Parameter( "Xt" , "float" , "Tensile strength in direction 1." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "Xc" , "float" , "Compressive strength in direction 1 (positive)." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "Yt" , "float" , "Tensile strength in direction 2." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "Yc" , "float" , "Compressive strength in direction 2 (positive)." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "S" , "float" , "In-plane shear strength." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
  )
