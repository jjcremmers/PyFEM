# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
from pyfem.materials.MaterialManager import MaterialManager

from numpy import zeros, dot
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class MultiMaterial( BaseMaterial ):

  def __init__ ( self, props ):

    BaseMaterial.__init__( self, props )
 
    self.matmodels = []
    
    for material in self.materials:    
      matProps            = getattr( props , material )
      matProps.rank       = props.rank
      matProps.solverStat = self.solverStat
  
      matmodel = MaterialManager( getattr( props , material ) )
      
      self.matmodels.append( matmodel )

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

  def getStress( self, deformation ):

    stress, tang = self.matmodels[deformation.iMat].getStress( deformation )
    
    self.outData = self.matmodels[deformation.iMat].outData()
    
    return stress , tang

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Combines several material models in one material block."

  # The parameters of the material block (see pyfem.util.parameters).
  parameters = (
    Parameter( "materials" , "list" , "Names of the sub-materials, in the order "
               "of their index; give a block with each name, with its own type "
               "and parameters." ),
  )
