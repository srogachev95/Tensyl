# Wall and section API

[Draw layers](../user-guide/prepared-wall.md) from the inner face out.
Pass a wall directly to a shell, a study or the section solver.

::: tensyl.wall
    options:
      members:
        - Sheet
        - Grid
        - Rib
        - Core
        - Wall
        - Section
        - WallDerivative
        - layup
        - orthogrid
        - isogrid
        - sandwich
