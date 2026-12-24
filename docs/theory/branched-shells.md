# Stability inside a shell span

A barrel can buckle while both end rings stay nearly motionless. To retain that
mode, check each constrained span interior as well as the junctions. With
interior coordinates i and retained ring coordinates b, elimination gives

\[
 S = K_{bb}-K_{bi} K_{ii}^{-1}K_{ib}.
\]

Solve the banded interior systems rather than storing their inverse. For a
Hermitian tangent with nonsingular interior, the signs of the quadratic form
are the combined signs of the interior and S by block congruence
([Haynsworth, 1968](https://doi.org/10.1016/0024-3795%2868%2990050-5)).
Positive definiteness requires positive pivots in both. At a singular interior
the reduction cannot establish a critical load. Inspect the full tangent and
bracket the loss on equilibrated states.

The independent matrix test assembles three ends, including two with the
same orientation, by summing virtual work. It reverses the input order and
compares the full solution with interior back substitution. A diagonal
two-coordinate example crosses zero in the interior with constant ring
stiffness. Neither test by itself validates the shell interpolation.
