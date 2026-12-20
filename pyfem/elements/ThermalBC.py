# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from .Element import Element
from pyfem.util.shapeFunctions  import getElemShapeData
from numpy import dot, zeros, array, cross, outer
from math import sqrt
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class ThermalBC( Element ):
  
    def __init__ ( self, elnodes , props ):
    
        self.h = 0.
        self.epsilon = 0.
        self.extTemp = 0.

        self.stefanBoltzmann = 1.0

        Element.__init__( self, elnodes , props )

        self.dofTypes = [ 'temp' ]
        self.family = "SURFACE"
      
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
  
    def getTangentStiffness( self, elemdat ):
       
        sData = self.getShapeData( elemdat )

        for iData in sData:
            temp = sum(iData.h * elemdat.state)
            elemdat.fint += iData.h * self.h * (temp - self.extTemp) * iData.weight
            elemdat.stiff += outer(iData.h, iData.h) * self.h * iData.weight

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------
  
    def getShapeData( self , elemdat ):
 
        crd  = elemdat.coords  
        nNod = crd.shape[0]
     
        if self.rank == 2:
            b = zeros(3)
            b[2] = 1.0
     
            if nNod == 2:
                sData = getElemShapeData( elemdat.coords , elemType = "Line2" )
                a     = self.getDirection(crd,1,0)
            elif nNod == 3:
                sData = getElemShapeData( elemdat.coords , elemType = "Line3" )
                a     = self.getDirection(crd,2,0)
            else:
                raise RuntimeError("The rank is 2, the number of nodes must be 2 or 3.")
        elif self.rank == 3:
            if nNod == 3:
                a     = self.getDirection(crd,1,0)
                b     = self.getDirection(crd,2,0)
            elif nNod == 4:
                sData = getElemShapeData( elemdat.coords , elemType = "Quad4" )  
                a     = self.getDirection(crd,1,0)
                b     = self.getDirection(crd,2,0)
            elif nNod == 6:
                sData = getElemShapeData( elemdat.coords , elemType = "Tria6" ) 
                a     = self.getDirection(crd,1,0)
                b     = self.getDirection(crd,2,0) 
            elif nNod == 8:
                sData = getElemShapeData( elemdat.coords , elemType = "Quad8" )  
                a     = self.getDirection(crd,1,0)
                b     = self.getDirection(crd,2,0)       
            else:
                raise RuntimeError("The rank is 3, the number of nodes must be 3, 4, 6 or 8.")
        else:
            raise RuntimeError("The element must be rank 3.")
     
        for iData in sData:
            iData.normal = cross(a,b)
            iData.normal *= 1.0/sqrt(dot(iData.normal,iData.normal))
     
        return sData     
        
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def getDirection( self , crd , i , j ):
    
        direc = zeros(3)
    
        rank = crd.shape[1]
    
        direc[:rank] = crd[i,:] - crd[j,:]
    
        return direc

    # -- for the GUI --------------------------------------------------------
    # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
    # one-line summary and the parameters of its block in the input file,
    # with their kinds and defaults (see pyfem.util.parameters). The analysis
    # itself does not use them: a command-line-only version of PyFEM can omit
    # them, together with the import of Parameter.

    summary = "Boundary element for convective heat exchange with the surroundings."

    # The parameters of the element group (see pyfem.util.parameters). The
    # defaults are those set in __init__.
    parameters = (
        Parameter( "h" , "float" , "Heat transfer (convection) coefficient." ,
                   default = 0.0 , minimum = 0.0 , unit = "power/(area*temperature)" ),
        Parameter( "extTemp" , "float" , "Temperature of the surroundings." ,
                   default = 0.0 , unit = "temperature" ),
    )
    
       
              










           
