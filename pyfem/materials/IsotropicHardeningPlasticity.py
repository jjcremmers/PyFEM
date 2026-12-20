# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.materials.BaseMaterial import BaseMaterial
from pyfem.materials.MatUtils     import vonMisesStress,hydrostaticStress,Hardening

from math import sqrt
import numpy as np
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

class IsotropicHardeningPlasticity( BaseMaterial ):

  def __init__ ( self, props ):

    self.tolerance = 1.0e-6

    BaseMaterial.__init__( self, props )

    self.syield0 = self.syield
    self.ebulk3  = self.E / ( 1.0 - 2.0*self.nu )
    self.eg2     = self.E / ( 1.0 + self.nu )
    self.eg      = 0.5*self.eg2
    self.eg3     = 3.0*self.eg
    self.elam    = ( self.ebulk3 - self.eg2 ) / 3.0

    self.hardLaw = Hardening( props )

    self.ctang = np.zeros(shape=(6,6))

    self.ctang[:3,:3] = self.elam

    self.ctang[0,0] += self.eg2
    self.ctang[1,1] = self.ctang[0,0]
    self.ctang[2,2] = self.ctang[0,0]

    self.ctang[3,3] = self.eg
    self.ctang[4,4] = self.ctang[3,3]
    self.ctang[5,5] = self.ctang[3,3]
 
    self.setHistoryParameter( 'sigma'  , np.zeros(6) )
    self.setHistoryParameter( 'eelas'  , np.zeros(6) )
    self.setHistoryParameter( 'eplas'  , np.zeros(6) )
    self.setHistoryParameter( 'eqplas' , np.zeros(1) )

    self.commitHistory()

    #Set the labels for the output data in this material model
    self.outLabels = [ "S11" , "S22" , "S33" , "S23" , "S13" , "S12" , "Epl" ]
    self.outData   = np.zeros(7)

#------------------------------------------------------------------------------
#  pre:  kinematics object containing current strain (kinemtics.strain)
#  post: stress vector and tangent matrix
#------------------------------------------------------------------------------

  def getStress( self, kinematics ):

    eelas  = self.getHistoryParameter('eelas')   
    eplas  = self.getHistoryParameter('eplas')   
    eqplas = self.getHistoryParameter('eqplas')   
    sigma  = self.getHistoryParameter('sigma') 
  
    tang = self.ctang

    eelas += kinematics.dstrain

    sigma += self.ctang @ kinematics.dstrain

    smises = vonMisesStress( sigma )

    syield , hard = self.hardLaw.getHardening( eqplas )

    print(syield,eqplas)

    if smises > ( 1.0 + self.tolerance ) * syield:

      shydro = hydrostaticStress( sigma )
   
      flow = sigma

      flow[:3] = flow[:3]-shydro*np.ones(3)
      flow *= 1.0/smises

      syield = self.syield0

      deqpl = 0.0
      rhs   = syield

      k = 0
    
      while abs(rhs) > self.tolerance * self.syield0:

        k = k+1

        if k > 10:
          print("rrrr")

        rhs   = smises-self.eg3*deqpl - syield
        deqpl = deqpl+rhs/(self.eg3+hard)

        syield , hard = self.hardLaw.getHardening( eqplas + deqpl )
 
      eplas[:3] +=  1.5 * flow[:3] * deqpl
      eelas[:3] += -1.5 * flow[:3] * deqpl

      eplas[3:] +=  3.0 * flow[:3] * deqpl
      eelas[3:] += -3.0 * flow[:3] * deqpl

      sigma = flow * syield
      sigma[:3] += shydro * np.ones(3)

      eqplas += deqpl

      #output = 0.5*deqpl*(self.syield0+syield)
     
      effg   = self.eg*syield / smises
      effg2  = 2.0*effg
      effg3  = 3.0*effg
      efflam = 1.0/3.0 * ( self.ebulk3-effg2 )
      effhdr = self.eg3 * self.hard/(self.eg3+self.hard)-effg3
     
      tang[:3,:3] = efflam
    
      for i in range(3):
        tang[i,i]     += effg2
        tang[i+3,i+3] += effg

      tang += effhdr*np.outer(flow,flow)
 
    self.setHistoryParameter( 'eelas' , eelas  )
    self.setHistoryParameter( 'eplas' , eplas  )
    self.setHistoryParameter( 'sigma' , sigma  )
    self.setHistoryParameter( 'eqplas', eqplas )

    # Store output eplas

    self.outData[:6] = sigma
    self.outData[6]  = eqplas

    return sigma , tang           
 

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Von Mises plasticity with isotropic hardening, in 3D."

  # The parameters of the material block (see pyfem.util.parameters).
  # The hardening curve is a table (EqPlasStrains, Stresses) or a power law
  # (q); these keys and n, maxStrain and K are read by Hardening in
  # pyfem.materials.MatUtils.
  parameters = (
    Parameter( "E" , "float" , "Young's modulus." ,
               minimum = 0.0 , open_minimum = True , unit = "stress" ),
    Parameter( "nu" , "float" , "Poisson's ratio." ,
               minimum = -1.0 , maximum = 0.5 , open_minimum = True ,
               open_maximum = True ),
    Parameter( "syield" , "float" , "Initial yield stress." , unit = "stress" ),
    Parameter( "hard" , "float" , "Hardening modulus used in the tangent; read at "
               "the first plastic step." , unit = "stress" ),
    Parameter( "tolerance" , "float" , "Relative tolerance of the yield check and "
               "of the local iteration." , default = 1.0e-6 ),
    Parameter( "EqPlasStrains" , "list" , "Equivalent plastic strains of the "
               "hardening table, starting with 0; give it with Stresses." ,
               default = None ),
    Parameter( "Stresses" , "list" , "Yield stresses of the hardening table, "
               "starting with syield; needed with EqPlasStrains." ,
               default = None , unit = "stress" ),
    Parameter( "q" , "float" , "Exponent of the power-law hardening; used when "
               "EqPlasStrains is not given." , default = None ),
    Parameter( "K" , "float" , "Coefficient of the power-law hardening." ,
               default = None , default_text = "computed as syield*(E/syield)^q" ,
               unit = "stress" ),
    Parameter( "maxStrain" , "float" , "Largest equivalent plastic strain of the "
               "sampled power law." , default = 1.0 ),
    Parameter( "n" , "int" , "Number of segments of the hardening curve; for a "
               "table, the number of points minus one." , default = 20 ),
  )
