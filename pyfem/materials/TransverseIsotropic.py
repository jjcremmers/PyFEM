# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
from numpy import zeros, dot
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class TransverseIsotropic( BaseMaterial ):

  def __init__ ( self, props ):

    self.incremental = False
    
    #Call the BaseMaterial constructor
    BaseMaterial.__init__( self, props )

    #Create the hookean matrix
    self.H = zeros( (6,6) )
  
    fac = 1.0 / ((self.E1*self.E2)-(self.E1*self.nu12*self.nu12*self.E2)- \
              (self.nu12*self.nu12*self.E2*self.E2)- \
              (2.0*self.nu12*self.E2*self.nu12*self.nu12*self.E2)- \
              (self.nu12*self.nu12*self.E2*self.E2))
  
    self.H[0,0] = (self.E2-self.nu12*self.nu12*self.E2)*self.E1*self.E1*fac;
    self.H[0,1] = (self.nu12*self.E2+self.nu12*self.nu12*self.E2)*self.E1*self.E2*fac;
    self.H[0,2] = (self.nu12*self.nu12+self.nu12)*self.E2*self.E1*self.E2*fac;
    self.H[1,0] = self.H[0,1];
    self.H[1,1] = (self.E1-self.nu12*self.nu12*self.E2)*self.E2*self.E2*fac;
    self.H[1,2] = (self.nu12*self.E1+self.nu12*self.nu12*self.E2)*self.E2*self.E2*fac;
    self.H[2,0] = self.H[0,2];
    self.H[2,1] = self.H[1,2];
    self.H[2,2] = (self.E1-self.nu12*self.nu12*self.E2)*self.E2*self.E2*fac;
    self.H[3,3] = self.G12;                                       
    self.H[4,4] = self.G12;
    self.H[5,5] = self.G12;

    #Set the labels for the output data in this material model
    self.outLabels = [ "S11" , "S22" , "S33" , "S23" , "S13" , "S12" ]
    
    if self.incremental:
      self.setHistoryParameter( 'sigma'  , zeros(6) )
      self.commitHistory()

  def getStress( self, deformation ):

    if self.incremental:
      sigma = self.getHistoryParameter('sigma')  
      sigma += dot( self.H, deformation.dstrain )
      self.setHistoryParameter( 'sigma' , sigma )
    else:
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

  summary = "Linear elastic, transversely isotropic material in 3D."

  parameters = (
    Parameter( "E1" , "float" , "Young's modulus in the preferred (fibre) direction." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "E2" , "float" , "Young's modulus in the transverse directions." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "nu12" , "float" , "Major Poisson's ratio (also used as nu13 and nu23)." ),
    Parameter( "G12" , "float" , "Shear modulus, used for all three shear components." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "incremental" , "bool" , "Update the stress from the strain increment "
               "instead of the total strain." , default = False ),
  )
