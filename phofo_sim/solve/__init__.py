"""The ways to solve the equations of physics/ on a Model.

.. For readers of the code; the site lists these itself.

    eigen/
        The modes of a structure (modes.py: what ``optics.solve`` and ``mechanics.solve`` run), and the Bloch bands of
        a periodic cell (bloch.py).
    driven/
        The response to a source at given frequencies; ports that launch and measure a guided mode.
    modal/
        A driven response in terms of modes: projected on eigenmodes, or its poles and residues by AAA.

The linear algebra under all three (the factorizations, the eigensolver) is in linalg/.
"""
