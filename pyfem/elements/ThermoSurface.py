# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from .Element import Element
from pyfem.util.shapeFunctions  import getElemShapeData
from numpy import dot, outer, ix_
from math import pi
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class ThermoSurface( Element ):
  
  def __init__ ( self, elnodes , props ):
  
    self.emissivity   = 0.0
    self.convection   = 0.0
    self.extTemp      = 0.0
    self.axiSymmetric = False
    
    Element.__init__( self, elnodes , props )

    self.dofTypes = [ 'temp' ]
    self.Boltzman = 5.670373e-8
    self.extTemp4 = self.extTemp**4

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

  def getTangentStiffness ( self, elemdat ):
           
    sData = self.getShapeData( elemdat )
                                      
    for iData in sData:
    
      if self.axiSymmetric:
        r      = dot( elemdat.coords[:,0] , iData.h )
        weight = 2.0*pi*r*iData.weight
      else:
        weight = iData.weight
      
      temp     = sum( iData.h * elemdat.state )
                    
      elemdat.stiff += outer ( iData.h , iData.h ) * \
        ( self.convection + 4.0 * self.Boltzman * self.emissivity * temp**3 ) * weight
           
      elemdat.fint += iData.h * ( self.convection * ( temp - self.extTemp ) + \
        self.Boltzman * self.emissivity * ( temp**4 - self.extTemp4 ) ) * weight
           
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

  def getInternalForce ( self, elemdat ):
     
    sData = self.getShapeData( elemdat )
                       
    for iData in sData: 
    
      if self.axiSymmetric:
        r      = dot( elemdat.coords[:,0] , iData.h )
        weight = 2.0*pi*r*iData.weight
      else:
        weight = iData.weight        
        
      temp     = sum( iData.h * elemdat.state )
                               
      elemdat.fint += iData.h * ( self.convection * ( temp - self.extTemp ) + \
        self.Boltzman * self.emissivity * ( temp**4 - self.extTemp4 ) ) * weight
        
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
  
  def getShapeData( self , elemdat ):

   nNod = elemdat.coords.shape[0]
     
   if self.rank == 2:     
     if nNod == 2:
       return getElemShapeData( elemdat.coords , elemType = "Line2" )
     elif nNod == 3:
       return getElemShapeData( elemdat.coords , elemType = "Line3" )
     else:
       raise RuntimeError("The rank is 2, the number of nodes must be 2 or 3.")
   elif self.rank == 3:
     if nNod == 3:
       return getElemShapeData( elemdat.coords , elemType = "Tria3" )  
     elif nNod == 4:
       return getElemShapeData( elemdat.coords , elemType = "Quad4" )  
     elif nNod == 6:
       return getElemShapeData( elemdat.coords , elemType = "Tria6" ) 
     elif nNod == 8:
       return getElemShapeData( elemdat.coords , elemType = "Quad8" )  
     else:
       raise RuntimeError("The rank is 3, the number of nodes must be 3, 4, 6 or 8.")
   else:
     raise RuntimeError("The element must be rank 3.")
     
   return None   

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Boundary element for heat exchange with the surroundings by convection and radiation."

  # The parameters of the element group (see pyfem.util.parameters). The
  # defaults are those set in __init__.
  parameters = (
    Parameter( "convection" , "float" , "Convection coefficient." ,
               default = 0.0 , minimum = 0.0 , unit = "power/(area*temperature)" ),
    Parameter( "emissivity" , "float" , "Emissivity of the surface; 0 gives no "
               "radiation." ,
               default = 0.0 , minimum = 0.0 , maximum = 1.0 ),
    Parameter( "extTemp" , "float" , "Temperature of the surroundings (absolute when "
               "emissivity > 0)." ,
               default = 0.0 , unit = "temperature" ),
    Parameter( "axiSymmetric" , "bool" , "Multiply by 2 pi r, for use with the "
               "axisymmetric elements." ,
               default = False ),
  )
