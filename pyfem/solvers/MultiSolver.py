# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.util.BaseModule import BaseModule
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class

#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

class MultiSolver( BaseModule ):

    def __init__( self , props , globdat ):

        self.solverList = []

        BaseModule.__init__( self , props )
    
        for solverName in self.solvers:
            solverProps = getattr( self.myProps , str(solverName) )
            solverType  = solverProps.type
   
            props.currentModule = "solver."+str(solverName)
      
            exec("from pyfem.solvers."+solverType+" import "+solverType)
           
            self.solverList.append( eval(solverType+"( props , globdat )") )
        
        self.iSlv = 0
              
#-------------------------------------------------------------------------------
#
#-------------------------------------------------------------------------------

    def run( self , props , globdat ):
            
        self.solverList[self.iSlv].run( props, globdat )
        
        if not globdat.active and self.iSlv < len(self.solverList)-1:
            self.iSlv += 1
            globdat.active = True

    # -- for the GUI --------------------------------------------------------
    # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
    # one-line summary and the parameters of its block in the input file,
    # with their kinds and defaults (see pyfem.util.parameters). The analysis
    # itself does not use them: a command-line-only version of PyFEM can omit
    # them, together with the import of Parameter.

    summary = "Runs several solvers one after the other, each defined in a block inside the solver block."

    # The parameters of the solver (see pyfem.util.parameters). Each name in
    # solvers is a block inside this block, with the type and the parameters
    # of that solver.
    parameters = (
        Parameter( "solvers" , "list" , "Names of the solver blocks inside this block, in the "
                   "order in which they run." ),
    )
