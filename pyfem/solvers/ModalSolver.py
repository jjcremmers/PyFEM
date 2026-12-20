# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from pyfem.util.BaseModule import BaseModule

from numpy import zeros, array
from pyfem.fem.Assembly import assembleMass, assembleTangentStiffness

class ModalSolver ( BaseModule ):

  def __init__( self , props , globdat ):

    self.tol     = 1.0e-3
    self.iterMax = 10 

    BaseModule.__init__( self , props )

    self.fext  = zeros( len(globdat.dofs) )  
    self.fext[23] = 1000.

  def run( self , props , globdat ):

    globdat.cycle = 1
    
    K,fint  = assembleTangentStiffness( props, globdat )
    M,Mlump = assembleMass( props , globdat )
          
    globdat.vecs , globdat.vals = globdat.dofs.eigensolve( K, M )

    globdat.active = False 

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them.

  summary = "Meant to compute the vibration modes of a structure; cannot be imported (use DynEigSolver)."

  # ModalSolver has no parameters besides its type (see
  # pyfem.util.parameters): it sets tol and iterMax but does not use them.
  parameters = ()
