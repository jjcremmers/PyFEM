# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from .Element import Element
from pyfem.util.shapeFunctions  import getElemShapeData
from numpy import zeros, dot, outer, eye
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class ThermoContinuum( Element ):
  
  def __init__ ( self, elnodes , props ):
    Element.__init__( self, elnodes , props )

    self.rank = props.rank

    self.dofTypes = [ 'temp' ]
    
    self.D     = self.material.heatConductivity*eye(self.rank)
    self.capac = self.material.heatCapacity
    
    if self.rank == 2:    
      self.labels = [ "qx" , "qy" ]
    elif self.rank == 3:
      self.labels = [ "qx" , "qy" , "qz" ]
    
    self.transient = True
    self.theta = 1.0
    
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

  def getTangentStiffness ( self, elemdat ):
       
    sData = getElemShapeData( elemdat.coords )
    
    nDof = len(elemdat.coords)
    
    temp0 = elemdat.state - elemdat.Dstate
    
    if self.transient:
      ctt      = zeros(shape=(nDof,nDof))
      invdtime = 1.0/self.solverStat.dtime
                       
    for iInt,iData in enumerate(sData):        
      gradTemp = dot( iData.dhdx.transpose() , elemdat.state )
            
      elemdat.stiff += \
        dot ( iData.dhdx , dot( self.D , iData.dhdx.transpose() ) ) * iData.weight
     
      if self.transient:
        ctt += self.capac * outer( iData.h , iData.h ) * iData.weight
              
      self.appendNodalOutput( self.labels , dot(self.D,gradTemp) ) 
    
    if self.transient:  
      ktt0 = invdtime * ctt - elemdat.stiff * ( 1.0-self.theta )
      
      elemdat.stiff *= self.theta
      
      elemdat.stiff += invdtime * ctt 
        
    elemdat.fint += dot ( elemdat.stiff , elemdat.state )
      
    if self.transient:
      elemdat.fint += -dot ( ktt0 , temp0 )
     
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

  def getInternalForce ( self, elemdat ):
     
    nDof = self.dofCount()
    elemdat.stiff = zeros( shape=(nDof,nDof) )
    
    self.getTangentStiffness( elemdat )

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Continuum element for transient or steady-state heat conduction, in 2D and 3D."

  # The parameters of the element group (see pyfem.util.parameters).
  parameters = (
    Parameter( "material" , "block" , "The thermal properties, read by the element; "
               "the block has no type.",
      fields=(
        Parameter( "heatConductivity" , "float" , "The heat conductivity k; the element "
                   "uses k times the identity matrix.", minimum=0.0, open_minimum=True ),
        Parameter( "heatCapacity" , "float" , "The heat capacity per unit volume "
                   "(density times specific heat); 0 gives steady-state conduction.",
                   minimum=0.0 ),
      ) ),
  )
