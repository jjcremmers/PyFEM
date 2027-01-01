# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""Run jobs in a separate process, so that they can be stopped at any time."""

import multiprocessing
import traceback
from dataclasses import dataclass
from typing import Any

from pyfem.mesher.core.errors import MesherError


@dataclass(frozen=True)
class Outcome:
    """The result of a job, or the error that ended it."""

    value: Any = None
    error: MesherError | None = None


def _serve(connection) -> None:
    """Run jobs until the other side closes the connection."""
    while True:
        try:
            function, arguments = connection.recv()
        except EOFError:
            return
        try:
            outcome = Outcome(function(*arguments))
        except MesherError as error:
            outcome = Outcome(error=error)
        except Exception:
            details = traceback.format_exc()
            outcome = Outcome(error=MesherError(f"Unexpected error:\n{details}"))
        connection.send(outcome)


class Worker:
    """A process that runs one job at a time.

    The process stays alive between jobs, which saves its start-up time.
    """

    def __init__(self):
        self._process = None
        self._connection = None
        self.busy = False

    def submit(self, function, *arguments) -> None:
        """Start a job. The function must be importable by name."""
        if self.busy:
            raise RuntimeError("The worker is busy")
        if self._process is None or not self._process.is_alive():
            self._start()
        self._connection.send((function, arguments))
        self.busy = True

    def poll(self, timeout: float = 0) -> Outcome | None:
        """Return the outcome once the job has ended, otherwise ``None``."""
        if not self.busy or not self._connection.poll(timeout):
            return None
        try:
            outcome = self._connection.recv()
        except (EOFError, ConnectionError):
            self.stop()
            return Outcome(error=MesherError("The worker process stopped"))
        self.busy = False
        return outcome

    def stop(self) -> None:
        """Stop the process, together with any running job."""
        if self._process is not None:
            self._process.kill()
            self._process.join()
            self._connection.close()
        self._process = self._connection = None
        self.busy = False

    def _start(self) -> None:
        self.stop()
        # A forked process would inherit the state of Qt and VTK.
        context = multiprocessing.get_context("spawn")
        self._connection, remote = context.Pipe()
        self._process = context.Process(target=_serve, args=(remote,), daemon=True)
        self._process.start()
        # Only the worker may hold this end, or its exit would go unnoticed.
        remote.close()
