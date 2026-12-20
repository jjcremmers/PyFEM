# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Run a PyFEM analysis for the GUI, in a separate process.

The analysis runs exactly as ``pyfem <file.pro>`` on the command line
(``python -m pyfem.core.cli``), in the folder of the input file. Running it
as a process instead of in a thread of the GUI means that

* its output is read from the process; the GUI does not redirect
  ``sys.stdout``, and runs do not share any state;
* *Abort* stops the analysis at once, not only after the current step;
* an analysis that crashes cannot take the GUI down, and the window stays
  responsive while the analysis computes.

Results are read from the files the output modules write.
"""

import codecs
import os
import sys
from pathlib import Path
from typing import Optional, Union

from PySide6.QtCore import QObject, QProcess, QProcessEnvironment, QTimer, Signal

# Time an aborted analysis gets to stop before it is killed (milliseconds).
KILL_DELAY_MS = 3000


class AnalysisRunner(QObject):
    """Runs one PyFEM analysis at a time as a separate process.

    Signals:
        started(str): the analysis of the given input file started.
        output(str): text the analysis printed (stdout and stderr together).
        finished(bool, str): the analysis ended; True when it completed
            successfully, and a message for the user.
    """

    started = Signal(str)
    output = Signal(str)
    finished = Signal(bool, str)

    def __init__(self, parent: Optional[QObject] = None, python: str = sys.executable):
        super().__init__(parent)
        self.python = python
        self.input_file: Optional[Path] = None
        self._aborted = False
        self._decoder = None

        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.MergedChannels)
        self.process.readyReadStandardOutput.connect(self._read_output)
        self.process.finished.connect(self._process_finished)
        self.process.errorOccurred.connect(self._process_error)

        env = QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONUNBUFFERED", "1")   # show output while it is printed
        env.insert("PYTHONIOENCODING", "utf-8")
        env.insert("MPLBACKEND", "Agg")       # plots to files, never windows
        self.process.setProcessEnvironment(env)

    def command(self, input_file: Union[str, Path]) -> list:
        """The command line that runs ``input_file``."""
        return [self.python, "-m", "pyfem.core.cli", str(Path(input_file).name)]

    def is_running(self) -> bool:
        return self.process.state() != QProcess.NotRunning

    def start(self, input_file: Union[str, Path]) -> None:
        """Start the analysis of ``input_file`` (a saved .pro file)."""
        if self.is_running():
            raise RuntimeError("an analysis is already running")
        self.input_file = Path(input_file).resolve()
        self._aborted = False
        self._decoder = codecs.getincrementaldecoder("utf-8")(errors="replace")

        program, *arguments = self.command(self.input_file)
        self.process.setWorkingDirectory(str(self.input_file.parent))
        self.process.start(program, arguments)
        self.started.emit(str(self.input_file))

    def abort(self) -> None:
        """Stop the running analysis: ask first, kill if it does not stop."""
        if not self.is_running():
            return
        self._aborted = True
        if os.name == "nt":
            # Console programs on Windows ignore terminate().
            self.process.kill()
        else:
            self.process.terminate()
            QTimer.singleShot(KILL_DELAY_MS, self._kill_if_running)

    def wait(self, msecs: int = -1) -> bool:
        """Block until the analysis ended (for closing the window, tests)."""
        return self.process.waitForFinished(msecs)

    # -- process events ------------------------------------------------------

    def _kill_if_running(self) -> None:
        if self.is_running():
            self.process.kill()

    def _read_output(self) -> None:
        data = bytes(self.process.readAllStandardOutput())
        text = self._decoder.decode(data) if self._decoder else data.decode("utf-8", "replace")
        if text:
            self.output.emit(text)

    def _process_finished(self, exit_code: int, exit_status: QProcess.ExitStatus) -> None:
        self._read_output()
        if self._aborted:
            self.finished.emit(False, "Analysis aborted by user.")
        elif exit_status == QProcess.NormalExit and exit_code == 0:
            self.finished.emit(True, "Analysis completed.")
        elif exit_status == QProcess.CrashExit:
            self.finished.emit(False, "Analysis crashed; see the messages above.")
        else:
            self.finished.emit(False, f"Analysis failed (exit code {exit_code}); see the messages above.")

    def _process_error(self, error: QProcess.ProcessError) -> None:
        # A process that started reports its end through finished(); only a
        # process that never started needs a message here.
        if error == QProcess.FailedToStart:
            self.finished.emit(False, f"Could not start the analysis: {self.process.errorString()}")
