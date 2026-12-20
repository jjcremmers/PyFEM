# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.util.BaseModule import BaseModule

from numpy import zeros, array
from pyfem.fem.Assembly import assembleInternalForce, assembleTangentStiffness
from pyfem.fem.Assembly import assembleExternalForce, prepare, commit
from math import sin,cos,exp

import sys

from pyfem.util.logger   import getLogger
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

logger = getLogger()

#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------

class NonlinearSolver( BaseModule ):

  def __init__( self , props , globdat ):

    self.tol      = 1.0e-3
    self.iterMax  = 10

    self.maxCycle = sys.maxsize
    self.maxLam   = 1.0e20
    self.dtime    = 1.0
    self.loadFunc = "t"
    self.loadCases= []

    BaseModule.__init__( self , props )

    if self.maxLam > 1.0e19 and self.maxCycle == sys.maxsize:
      self.maxCycle = 5

    globdat.lam = 0.0
    globdat.solverStatus.dtime = self.dtime

    self.loadfunc = eval ( "lambda t : " + str(self.loadFunc) )
       
    if hasattr(self,"loadTable"):
      self.maxCycle      = len(self.loadTable)
      loadTable          = zeros(self.maxCycle+1)
      loadTable[1:]      = self.loadTable
      self.loadTable     = loadTable
 
#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------

  def run( self , props , globdat ):

    stat = globdat.solverStatus    
    stat.increaseStep()
    
    self.writeHeader( stat.cycle )
        
    dofCount = len(globdat.dofs)
    
    a     = globdat.state
    Da    = globdat.Dstate

    Da[:] = zeros( dofCount )
    fint  = zeros( dofCount ) 
        
    self.setLoadAndConstraints( globdat )

    prepare( props , globdat )
    
    K,fint = assembleTangentStiffness( props, globdat )

    error = 1.

    self.setLoadAndConstraints( globdat )
    
    fext   = assembleExternalForce   ( props, globdat )
    
    logger.info('    Newton-Raphson............ : L2-norm residual')    
        
    while error > self.tol:

      stat.iiter += 1
	      
      da = globdat.dofs.solve( K, fext - fint )

      Da[:] += da[:]
      a [:] += da[:]

      K,fint = assembleTangentStiffness( props, globdat )
  
      # note that the code is different from the one presented in the book, which
      # is slightly shorter for the sake of clarity.
      # In the case of a prescribed displacement, the external force is zero
      # and hence its norm is zero. In that case, the norm of the residue is not
      # divided by the norm of the external force.

      norm = globdat.dofs.norm( fext )
  
      if norm < 1.0e-16:
        error = globdat.dofs.norm( fext-fint )
      else:
        error = globdat.dofs.norm( fext-fint ) / norm

      logger.info(f'    Iteration {stat.iiter:4d} ........... : {error:6.4e}')

      globdat.dofs.setConstrainFactor( 0.0 )

      if stat.iiter == self.iterMax and error > self.tol:
        raise RuntimeError('Newton-Raphson iterations did not converge!')

    # Converged
    
    logger.info('                                 Converged')
          
    globdat.elements.commitHistory()

    Da[:]  = zeros( len(globdat.dofs) )

    globdat.K = K
    globdat.fint = fint

    commit ( props , globdat )
    
    if stat.cycle == self.maxCycle or globdat.lam > self.maxLam:
      globdat.active = False 
      
    self.writeFooter( globdat )      

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

  def setLoadAndConstraints( self , globdat ):
 
    if hasattr(self,"loadTable"):
      cycle = globdat.solverStatus.cycle
      
      globdat.lam  = self.loadTable[cycle]
      globdat.dlam = self.loadTable[cycle]-self.loadTable[cycle-1]

      globdat.dofs.setConstrainFactor( globdat.dlam )
            
      globdat.solverStatus.lam = globdat.lam
    else:   
      globdat.lam  = self.loadfunc( globdat.solverStatus.time )
      lam0         = self.loadfunc( globdat.solverStatus.time - globdat.solverStatus.dtime )
    
      globdat.dlam = globdat.lam - lam0
      globdat.dofs.setConstrainFactor( globdat.dlam )
    
      globdat.solverStatus.lam = globdat.lam

      logger.debug('  ---- main load -------------------------')
      logger.debug(f'    loadFactor       : {globdat.lam:4.2f}')
      logger.debug(f'    incr. loadFactor : {globdat.dlam:4.2f}')

      for loadCase in self.loadCases:
        loadProps = getattr( self.myProps, loadCase )
        loadfunc = eval ( "lambda t : " + str(loadProps.loadFunc) )
        lam  = loadfunc( globdat.solverStatus.time )
        lam0 = loadfunc( globdat.solverStatus.time - globdat.solverStatus.dtime )
        dlam = lam - lam0
        globdat.dofs.setConstrainFactor( dlam , loadProps.nodeTable )
           
        logger.debug(f'  ---- {loadCase} ---------------------')
        logger.debug(f'    loadFactor       : {lam:4.2f}')
        logger.debug(f'    incr. loadFactor : {dlam:4.2f}')


      

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Quasi-static load-controlled solver with full Newton-Raphson iterations in every step."

  # The parameters of the solver (see pyfem.util.parameters). The defaults
  # are those set in __init__.
  parameters = (
    Parameter( "tol" , "float" , "Tolerance on the norm of the residual, relative to the "
               "external force (absolute when that is zero)." , default = 1.0e-3 ,
               minimum = 0.0 , open_minimum = True ),
    Parameter( "iterMax" , "int" , "Iteration count at which the analysis stops with an "
               "error." , default = 10 , minimum = 1 ),
    Parameter( "maxCycle" , "int" , "Number of steps." , default = None ,
               default_text = "5, or no limit when maxLam is given; the length of loadTable" ,
               minimum = 1 ),
    Parameter( "maxLam" , "float" , "The analysis stops after the first step with a load "
               "factor larger than maxLam." , default = 1.0e20 ),
    Parameter( "dtime" , "float" , "Time increment per step." , default = 1.0 ,
               minimum = 0.0 , open_minimum = True ),
    Parameter( "loadFunc" , "str" , "Load factor as an expression in the time t; not used "
               "with loadTable." , default = "t" ),
    Parameter( "loadTable" , "list" , "Load factor of every step; sets the number of "
               "steps." , default = None ),
    Parameter( "loadCases" , "list" , "Names of load-case blocks inside this block, each "
               "with a nodeTable and a loadFunc for its prescribed values." , default = [] ),
  )
