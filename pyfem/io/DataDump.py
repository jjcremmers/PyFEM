# SPDX-License-Identifier: MIT
# Copyright (c) 2011–2026 Joris J.C. Remmers

from typing import Any
import pickle
from pyfem.util.BaseModule import BaseModule
from pyfem.util.parameters import Parameter  # for the GUI; see the end of the class


class DataDump(BaseModule):
    """Module for saving simulation state to disk using pickle serialization.
    
    Periodically saves the properties and global data to a pickle file,
    allowing simulation restart or post-processing.
    """

    def __init__(self, props: Any, globdat: Any) -> None:
        """Initialize the DataDump module.
        
        Args:
            props: Properties dictionary containing module configuration.
            globdat: Global data object containing simulation state.
        """
        self.prefix = globdat.prefix
        self.extension = ".dump"
        self.lastOnly = False

        BaseModule.__init__(self, props)
        
        if not hasattr(props, "interval"):
            self.interval = 1
            
        if self.lastOnly:
            self.interval = 1

    def run(self, props: Any, globdat: Any) -> None:
        """Save simulation state to a pickle file.
        
        Writes the current properties and global data to a pickle file
        at intervals specified by the interval attribute.
        
        Args:
            props: Properties dictionary containing simulation parameters.
            globdat: Global data object containing current simulation state.
        """
        cycle = globdat.solverStatus.cycle
        
        if cycle % self.interval == 0:
            self.writeHeader()
            
            data = {}
            data["props"] = props
            data["globdat"] = globdat
            
            if self.lastOnly:
                name = str(self.prefix + self.extension)
            else:
                name = str(self.prefix + "_" + str(cycle) + self.extension)
            
            pickle.dump(data, open(name, "wb"))

    # -- for the GUI --------------------------------------------------------
    # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
    # one-line summary and the parameters of its block in the input file,
    # with their kinds and defaults (see pyfem.util.parameters). The analysis
    # itself does not use them: a command-line-only version of PyFEM can omit
    # them, together with the import of Parameter.

    summary = "Saves the properties and the global data to a pickle file, for a restart or post-processing."

    # The parameters of the module (see pyfem.util.parameters). The
    # defaults are those set in __init__. The key interval of the block is
    # not declared: __init__ replaces it by 1 unless the input file has a
    # top-level key interval (it tests props instead of the block).
    parameters = (
        Parameter("lastOnly", "bool", "Write only one file, <prefix><extension>, "
                  "which is overwritten in every cycle.", default=False),
        Parameter("prefix", "str", "The first part of the file name; the files "
                  "are <prefix>_<cycle><extension>.", default=None,
                  default_text="the name of the input file"),
        Parameter("extension", "str", "The extension of the file name.",
                  default=".dump"),
    )
