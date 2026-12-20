# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
from numpy import zeros, dot, sqrt
from math import exp 
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class XuNeedleman( BaseMaterial ):

  def __init__ ( self, props ):

    BaseMaterial.__init__( self, props )

    self.r = 0.
    self.q = 1.

    self.vnmax = self.Gc/(2.71828183*self.Tult);
    self.vtmax = self.q*self.Gc/(1.16580058*self.Tult);

    if props.rank == 2:
      self.outLabels = [ "Tn" , "Ts" ]
    elif props.rank == 3:
      self.outLabels = [ "Tn" , "Ts1" , "Ts2" ]
    
    self.setHistoryParameter( 'dissipation', 0. )
    self.commitHistory()    

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------

  def getStress( self, deformation ):
         
    rank = self.rank
    
    stress = zeros( rank )
    tang   = zeros( (rank,rank) )
    
    if rank == 3:
      beta = zeros(2)
      shear = sqrt( dot( deformation.strain[1:,1:] , deformation.strain[1:,1:] ) )
                                         
      if shear > 1.0e-12:
        beta[0] = deformation.strain[1] / shear
        beta[1] = deformation.strain[2] / shear        
      else:
        beta[0] = 0.70710678
        beta[1] = 0.70710678        
      
      deformation.strain[1] = shear  
        
    t1 = 1.0/self.vnmax
    t3 = deformation.strain[0]*t1
    t4 = exp(-t3)
    t6 = 1.0-self.q
    t9 = 1.0/(self.r-1.0)
    t12 = (self.r-self.q)*t9
    t14 = self.q+t12*t3
    t15 = deformation.strain[1]*deformation.strain[1]
    t16 = self.vtmax*self.vtmax
    t17 = 1.0/t16
    t18 = 0.0
    t19 = exp(-t15*t17)
    t24 = self.Gc*t4

    stress[0] = -t4*((1.0-self.r+t3)*t6*t9-t14*t19)*self.Gc*t1+ \
                 t24*(t1*t6*t9-t12*t1*t19)
    stress[1] = 2.0*t24*t14*deformation.strain[1]*t17*t19

    t1  = self.vnmax*self.vnmax
    t4  = 1/self.vnmax
    t5  = deformation.strain[0]*t4
    t6  = exp(-t5)
    t8  = 1.0-self.q
    t11 = 1/(self.r-1.0)
    t14 = (self.r-self.q)*t11
    t16 = self.q+t14*t5
    t17 = deformation.strain[1]*deformation.strain[1]
    t18 = self.vtmax*self.vtmax
    t19 = 1/t18
    t21 = exp(-t17*t19)
    t26 = self.Gc*t4
    t38 = t19*t21
    t41 = self.Gc*t6
    t46 = -t26*t6*t16*deformation.strain[1]*t38+t41*t14*t4*deformation.strain[1]*t38
    t52 = t18*t18
    
    tang[0,0] = self.Gc/t1*t6*((1.0-self.r+t5)*t8*t11-t16*t21)- \
                  2.0*t26*t6*(t4*t8*t11-t14*t4*t21)
    tang[0,1] = 2.0*t46
    tang[1,0] = 2.0*t46
    tang[1,1] = 2.0*t41*t16*t19*t21-4.0*t41*t16*t17/t52*t21
    
    totalDiss = self.getPhi( deformation.strain ) - \
                  0.5 * sum( deformation.strain*stress)
    
    deformation.g = totalDiss - self.getHistoryParameter('dissipation')        
    
    deformation.dgdstrain = zeros(2)
          
    if deformation.g < 0.0:
      deformation.g = 0.
    else:
      self.setHistoryParameter( 'dissipation', totalDiss )
      deformation.dgdstrain = 0.5 * ( stress - dot( deformation.strain , tang ) )
      
    if rank == 2:  
      self.outData = stress
    elif rank == 3:
      if shear > 1.0e-12:
        Kss = stress[1] / shear
      else:
        Kss = tang[1,1]
        
      trac2D = stress[1]
      tang01 = tang[0,1] 
      tang11 = tang[1,1]       
      
      
      stress[1] = beta[0] * trac2D
      stress[2] = beta[1] * trac2D      
      
      tang[0,1] = beta[0] * tang01
      tang[0,2] = beta[1] * tang01
            
      tang[1,0] = tang[0,1]
      tang[1,1] = Kss + beta[0]*beta[1]*(tang11 - Kss )
      tang[1,2] = beta[0]*beta[1]*(tang11 - Kss )
      
      tang[2,0] = tang[0,2]
      tang[2,1] = tang[1,2]
      tang[2,2] = Kss + beta[1]*beta[1]*(tang11 - Kss)
                       
    return stress,tang
    
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------    
        
  def getPhi( self , jump ):

    if jump[0] < 0.:
      return 0.
    else:
     dn =  jump[0]/self.vnmax
     dt  = jump[1]/self.vtmax
     dt2 = dt*dt

    return self.Gc+self.Gc*exp(-dn)*((1.-self.r+dn)*(1.-self.q)/(self.r-1.)- \
             (self.q+(self.r-self.q)/(self.r-1.)*dn)*exp(-dt2))

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Exponential cohesive law (Xu and Needleman) for interface elements."

  parameters = (
    Parameter( "Tult" , "float" , "Peak traction in opening and in shear." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "Gc" , "float" , "Fracture energy in opening and in shear." ,
               minimum = 0.0 , open_minimum = True , unit = "energy/area" ),
  )
