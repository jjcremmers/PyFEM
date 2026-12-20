# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.util import logger
from pyfem.util.BaseModule import BaseModule

import numpy as np
from pyfem.fem.Assembly import assembleInternalForce, assembleTangentStiffness, commit
from pyfem.fem.Assembly import assembleExternalForce
from pyfem.util.logger import getLogger,separator
import sys
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

logger = getLogger()


#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------

class StaggeredSolver ( BaseModule ):

  def __init__( self , props , globdat ):

    self.tol      = 1.0e-3
    self.iterMax  = 10 

    self.maxCycle = sys.maxsize
    self.maxLam   = 1.0e20
    self.dtime    = 1.0
    self.loadFunc = "t"
    self.loadCases= []
    
    BaseModule.__init__( self , props )

    self.fext  = np.zeros( len(globdat.dofs) )  
    
    self.solvers = []
        
    dofsToRemove = [e for e in globdat.dofs.dofTypes if e not in self.solver1.dofTypes ]
    self.solver1.cons = globdat.dofs.copyConstrainer(dofsToRemove)     
    
    dofsToRemove = [e for e in globdat.dofs.dofTypes if e not in self.solver2.dofTypes ]        
    self.solver2.cons = globdat.dofs.copyConstrainer(dofsToRemove)
    
    self.solvers.append(self.solver1)
    self.solvers.append(self.solver2)
    
    self.loadfunc = eval ( "lambda t : " + str(self.loadFunc) )
    globdat.solverStatus.dtime = self.dtime
 
#------------------------------------------------------------------------------
#
#------------------------------------------------------------------------------
   
  def run( self , props , globdat ):

    stat = globdat.solverStatus
    
    self.stat = stat
    
    stat.increaseStep()
    
    self.writeHeader( stat.cycle )    

    for solver in self.solvers:
           
      stat.iiter = 0
      error      = 1.0
      
      K,fint = assembleTangentStiffness( props, globdat )
      fext   = assembleExternalForce   ( props, globdat )       
      
      self.setLoadAndConstraints( solver.cons )
      
      da = globdat.dofs.solve( K, fext - fint, solver.cons )
      
      globdat.state += da  
      
      logger.info(f'    Solver.................... : {solver.name}')
          
      if solver.type == "Nonlinear":
      
        if solver.name == "dummy":
          norm = 1.0
        else:
          norm = globdat.dofs.norm( fext - fint, solver.cons )
        
        logger.info('      Newton-Raphson........... : L2-norm residual')
      
        while error > self.tol:
        
          stat.iiter += 1
          
          K,fint = assembleTangentStiffness( props, globdat )
       
          solver.cons.setConstrainFactor(0.0)
          
          da = globdat.dofs.solve( K, fext - fint, solver.cons )

          globdat.state += da  
          
          if solver.name == "dummy":
            error = 1.0e-8           
          elif norm < 1.0e16:
            error = globdat.dofs.norm( fext-fint, solver.cons )
          else:
            error = globdat.dofs.norm( fext-fint ) / norm
            
          logger.info(f'      Iteration {stat.iiter:4d} ........... : {error:6.4e}')
      
          if stat.iiter == self.iterMax and error > self.tol:
            raise RuntimeError('Newton-Raphson iterations did not converge!')
         
    # Combine results and calculate stresses
    
    globdat.fint = assembleInternalForce( props, globdat )

    commit ( props, globdat )    

    globdat.elements.commitHistory()
    
    if stat.cycle == self.maxCycle: # or globdat.lam > self.maxLam:
      globdat.active = False 

    separator()
    self.writeFooter( globdat )      
      

#---------------------------------------------------------------------------
#
#  -------------------------------------------------------------------------


  def setLoadAndConstraints( self , cons ):
 
    time  = self.stat.time
    time0 = time - self.stat.dtime
    
    lam     = self.loadfunc( time  )
    lam0    = self.loadfunc( time0 )

    dlam = lam - lam0
    
    cons.setConstrainFactor( dlam )

    for loadCase in self.loadCases:
      loadProps = getattr( self.myProps, loadCase )
      
      loadfunc = eval ( "lambda t : " + str(loadProps.loadFunc) )
      lam  = loadfunc( time  )
      lam0 = loadfunc( time0 )
      dlam = lam - lam0
      cons.setConstrainFactor( dlam , loadProps.nodeTable )

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them, together with the import of Parameter.

  summary = "Solves a coupled problem in a staggered way, one group of degrees of freedom at a time."

  # The parameters of the solver (see pyfem.util.parameters). The defaults
  # are those set in __init__ (maxCycle: sys.maxsize). solver1 and solver2
  # are blocks with the keys below; they have no solver type of PyFEM.
  subSolverFields = (
    Parameter( "name" , "str" , "Name printed in the log; dummy makes a Nonlinear "
               "sub-solver stop after one iteration." ),
    Parameter( "type" , "str" , "Nonlinear for Newton-Raphson iterations; any other value "
               "(the examples use Linear) gives one linear solve." ),
    Parameter( "dofTypes" , "list" , "Degree-of-freedom types solved by this sub-solver; "
               "all others are kept fixed." ),
  )

  parameters = (
    Parameter( "solver1" , "block" , "First sub-solver, solved first in every step." ,
               fields = subSolverFields ),
    Parameter( "solver2" , "block" , "Second sub-solver, solved after solver1." ,
               fields = subSolverFields ),
    Parameter( "maxCycle" , "int" , "Number of steps." , default = None ,
               default_text = "no limit" , minimum = 1 ),
    Parameter( "dtime" , "float" , "Time increment per step." , default = 1.0 ,
               minimum = 0.0 , open_minimum = True ),
    Parameter( "loadFunc" , "str" , "Load factor of the prescribed values as an "
               "expression in the time t." , default = "t" ),
    Parameter( "loadCases" , "list" , "Names of load-case blocks inside this block, each "
               "with a nodeTable and a loadFunc for its prescribed values." , default = [] ),
    Parameter( "tol" , "float" , "Tolerance on the absolute norm of the residual of a "
               "Nonlinear sub-solver." , default = 1.0e-3 , minimum = 0.0 ,
               open_minimum = True ),
    Parameter( "iterMax" , "int" , "Iteration count at which the analysis stops with an "
               "error." , default = 10 , minimum = 1 ),
  )
