# Test data

`examples/` holds copies of the PyFEM examples whose contents the GUI tests
(`testGui.py`, `testGuiProject.py`) check, in the same folders as in the
`examples/` folder of the repository. The tests use these copies, so that
editing an example (for instance with the GUI) does not make them fail.

When an example changes on purpose and a test should follow it, copy the new
version here and update the test.
