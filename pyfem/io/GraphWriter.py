# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from typing import Any, List
import matplotlib.pyplot as plt
from numpy import ndarray, zeros

from pyfem.util.BaseModule import BaseModule
from pyfem.util.dataStructures import Properties
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class


class GraphWriter(BaseModule):
    """Module for writing graph data to files and optionally displaying on screen.
    
    Collects specified output variables at each time step and writes them to
    a file. Can also display real-time plots using matplotlib.
    """

    def __init__(self, props: Any, globdat: Any) -> None:
        """Initialize the GraphWriter module.
        
        Args:
            props: Properties dictionary containing module configuration,
                   including columns to output.
            globdat: Global data object containing simulation state.
        """
        self.prefix = globdat.prefix
        self.extension = ".out"
        self.onScreen = False

        BaseModule.__init__(self, props)

        if not hasattr(self, "filename"):
            self.filename = self.prefix + self.extension
        
        self.columndata: List[Any] = []

        for i, col in enumerate(self.columns):

            if hasattr(self, col):
                colProps = getattr(self, col)
            else:
                colProps = Properties()
                
            if not hasattr(colProps, "type"):
                colProps.type = col
            
            if not hasattr(colProps, "factor"):
                colProps.factor = 1.0
                
            if hasattr(colProps, "node"):
                if type(colProps.node) == str:
                    colProps.node = globdat.nodes.groups[colProps.node]

            self.columndata.append(colProps)

        if self.onScreen:
            globdat.onScreen = True

            self.fig = plt.figure(figsize=(3, 4), dpi=160)
            self.ax1 = plt.subplot()
            
        self.outfile = open(self.filename, 'w')

        if self.onScreen:
            self.output: List[List[float]] = []
            
        self.outfile = open(self.filename, 'w')

        self.run(props, globdat)

    def run(self, props: Any, globdat: Any) -> None:
        """Write graph data for the current simulation step.
        
        Collects data from all configured columns and writes them to the
        output file. If onScreen is enabled, updates the matplotlib plot.
        
        Args:
            props: Properties dictionary (not used in this method).
            globdat: Global data object containing current simulation state.
        """
        self.writeHeader()
        
        a: List[float] = []

        for i, col in enumerate(self.columndata):
            
            if col.type in globdat.outputNames:
                data = globdat.getData(col.type, col.node)
                
            elif hasattr(globdat, col.type):
                b = getattr(globdat, col.type)
                if type(b) is ndarray:
                    if hasattr(col,"node"):
                        if type(col.node) is list:
                            data = 0.0
                            for nod in col.node:
                                data += b[globdat.dofs.getForType(int(nod), col.dof)]
                        else:
                            data = b[globdat.dofs.getForType(col.node, col.dof)]
                    
                    elif hasattr(col,"comp"):
                        data = b[col.comp]

                else:
                    data = b

            elif col.type in globdat.outputNames:
                data = globdat.getData(col.type, col.node)
                
            elif hasattr(globdat.solverStatus, col.type):
                data = getattr(globdat.solverStatus, col.type)
                
            else:
                data = 0.0
        
            data = data * col.factor

            a.append(data)
        
            self.outfile.write(str(data) + ' ',)

        self.outfile.write('\n')
        self.outfile.flush()

        if self.onScreen:
            self.output.append(a)
            
            plt.sca(self.ax1)
            plt.cla()
            
            plt.xlabel(self.columns[0])
            plt.ylabel(self.columns[1])
            
            plt.plot([x[0] for x in self.output], [x[1] for x in self.output], 'ro-')
        
            plt.pause(0.001)
            
            self.fig.savefig(self.prefix + '.png')
        
        if not globdat.active:
            self.outfile.close

    # -- for the GUI --------------------------------------------------------
    # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
    # one-line summary and the parameters of its block in the input file,
    # with their kinds and defaults (see pyfem.util.parameters). The analysis
    # itself does not use them: a command-line-only version of PyFEM can omit
    # them, together with the import of Parameter.

    summary = "Writes chosen quantities, such as a displacement and a load, to one line of a text file per step, for a load-displacement graph."

    # The parameters of the module (see pyfem.util.parameters). The
    # defaults are those set in __init__.
    #
    # Every name in columns can have a block with the same name in the
    # block of the module; its name comes from the list, so it cannot be
    # declared here. A column block can have the keys
    #   type   (str)   the quantity; default the column name: a nodal output
    #                  label (S11, Tn, ...), a vector of globdat (state,
    #                  fint, fhat, ...), another attribute of globdat (lam)
    #                  or an attribute of globdat.solverStatus (cycle,
    #                  iiter, time, dtime, lam); anything else gives 0.0;
    #   node   (int, list or str)  a node ID, a list of node IDs or a node
    #                  group name (summed over the nodes; a single ID for a
    #                  nodal output label);
    #   dof    (str)   the DOF type at node for a globdat vector, e.g. "u";
    #   comp   (int)   the component of a globdat vector, counted from 0,
    #                  used when node is not given;
    #   factor (float) a scale factor; default 1.0.
    parameters = (
        Parameter("columns", "list", "The names of the columns; a block with the "
                  "same name can set type (the quantity, default the name), node, "
                  "dof, comp and factor (default 1.0) of a column."),
        Parameter("onScreen", "bool", "Also plot the second column against the "
                  "first and save the plot as <prefix>.png.", default=False),
        Parameter("filename", "str", "The name of the output file.", default=None,
                  default_text="<input file name>.out"),
        Parameter("prefix", "str", "The first part of the file names.",
                  default=None, default_text="the name of the input file"),
        Parameter("extension", "str", "The extension of the file; used when "
                  "filename is not given.", default=".out"),
    )
