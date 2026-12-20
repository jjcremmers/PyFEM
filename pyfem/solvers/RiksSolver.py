# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.util.BaseModule import BaseModule

from numpy import zeros, array, dot
from pyfem.fem.Assembly import assembleTangentStiffness

from pyfem.util.logger   import getLogger
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

logger = getLogger()

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------

class RiksSolver( BaseModule ):

  def __init__( self , props , globdat ):

    self.tol       = 1.0e-5
    self.optiter   = 5
    self.iterMax   = 10
    self.fixedStep = False
    self.maxFactor = 1.0e20

    globdat.totalFactor = 1.0
    globdat.factor    = 1.0
    self.maxLam    = 1.0e20

    dofCount    = len(globdat.dofs)

    BaseModule.__init__( self , props )

    if not hasattr(globdat,"Daprev"):
      globdat.Daprev    = zeros( dofCount )
      globdat.Dlamprev  = 1.0

    globdat.lam    = 1.0

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------

  def run( self , props , globdat ):
    
    stat = globdat.solverStatus    
    stat.increaseStep()
    
    self.writeHeader( stat.cycle )     
   
    a    = globdat.state
    Da   = globdat.Dstate
    fhat = globdat.fhat
 
    logger.info('    Newton-Raphson............ : L2-norm residual') 
      
    # Initialize Newton-Raphson iteration parameters  

    error = 1.
 
    # Predictor

    if stat.cycle == 1:    
      K,fint = assembleTangentStiffness( props, globdat )      
      Da1    = globdat.dofs.solve( K , globdat.lam*fhat )
      Dlam1  = globdat.lam
    else:
      Da1    = globdat.factor * globdat.Daprev
      Dlam1  = globdat.factor * globdat.Dlamprev
      globdat.lam += Dlam1
  
    a [:] += Da1[:]
    Da[:] =  Da1[:]

    Dlam = Dlam1

    K,fint = assembleTangentStiffness( props, globdat )  

    res = globdat.lam*fhat-fint  

    while error > self.tol:

      stat.iiter += 1

      d1 = globdat.dofs.solve( K , fhat )
      d2 = globdat.dofs.solve( K , res )
       
      ddlam = -dot(Da1,d2)/dot(Da1,d1)
      dda   = ddlam*d1 + d2
       
      Dlam        += ddlam
      globdat.lam += ddlam
      
      Da[:] += dda[:]
      a [:] += dda[:]

      K,fint = assembleTangentStiffness( props, globdat )

      res = globdat.lam*fhat-fint
 
      error  = globdat.dofs.norm( res ) / globdat.dofs.norm( globdat.lam*fhat )

      logger.info(f'    Iteration {stat.iiter:4d} ........... : {error:6.4e}')

      if stat.iiter == self.iterMax and error > self.tol:
        raise RuntimeError('Newton-Raphson iterations did not converge!')

    # Converged

    logger.info('                                 Converged')
    
    globdat.elements.commitHistory()

    globdat.fint = fint

    if not self.fixedStep:
      globdat.factor = pow(0.5,0.25*(stat.iiter-self.optiter))
      globdat.totalFactor *= globdat.factor

    if globdat.totalFactor > self.maxFactor:
      globdat.factor = 1.0

    globdat.Daprev[:] = Da[:]
    globdat.Dlamprev  = Dlam

    if globdat.lam > self.maxLam or stat.cycle > 1000:
      globdat.active=False
      
    self.writeFooter( globdat )      

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Path-following (arc-length) solver that can follow limit points and snap-backs."

  # The parameters of the solver (see pyfem.util.parameters). The defaults
  # are those set in __init__.
  parameters = (
    Parameter( "tol" , "float" , "Tolerance on the norm of the residual, relative to the "
               "external force." , default = 1.0e-5 , minimum = 0.0 ,
               open_minimum = True ),
    Parameter( "iterMax" , "int" , "Iteration count at which the analysis stops with an "
               "error." , default = 10 , minimum = 1 ),
    Parameter( "optiter" , "int" , "Optimal number of iterations per step; sets the size "
               "of the next step unless fixedStep is true." , default = 5 , minimum = 1 ),
    Parameter( "fixedStep" , "bool" , "Use the previous converged increment as predictor "
               "without scaling it." , default = False ),
    Parameter( "maxFactor" , "float" , "Upper bound on the product of all step factors; "
               "above it the step size is no longer scaled." , default = 1.0e20 ),
    Parameter( "maxLam" , "float" , "The analysis stops after the first step with a load "
               "factor larger than maxLam (otherwise after 1001 steps)." ,
               default = 1.0e20 ),
  )
