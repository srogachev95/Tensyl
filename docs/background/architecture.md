# Follow one shell solve

Start at the [tank example](../getting-started/first-tank.md). The drawing
specifies the wall datum, section, meridian, connections and boundary data.
A solve keeps those inputs separate from the mesh and from the computed state.

## Where to look

```text
materials, sections, geometry, cells
              ↓
        prepared wall
              ↓
shells/drawing     parts, lands, supports, rings, cavities and loads
       element     interpolation, kinematics and energy density
       system      coordinates, constraints, pressure work and tangents
       solve       direct, batched and Krylov corrections
       results     station values, strength, spacing and probes
       analysis    load paths, stability, refinement, sizing and gradients
              ↓
     study, inspection, files and adapters
```

The arrows follow the data. Source dependencies go back up the page.
The public assembly starts preparation on demand so that wall calculations
can run without importing JAX or SciPy.

1. **Prepare the wall.** `prepare(wall)` determines the section stiffness,
   mass and recovery operators at one datum. See [axes and reference
   surface](../theory/conventions.md) before changing an offset.
2. **Prepare the mesh.** `assembly.prepare(...)` evaluates the exact meridian
   and stores interpolation and quadrature data. Adjacent tangent spans can
   share coordinates. A connection with slip, offsets or several branches
   needs an explicit map between ring and span motion.
3. **Balance the case.** Element derivatives give internal forces and
   stiffness. The system adds pressure work and ring actions, then restricts
   the balance equations to admissible motion. A direct or iterative solve
   gives a correction. Check the [equilibrium criteria](../user-guide/equilibrium.md)
   before interpreting reactions. Fixing a free rigid coordinate cannot
   supply an external reaction.
4. **Read the state.** `state.at(...)` locates the element and interpolates
   its displacement before evaluating strain. At an interface, select the
   part and the side of the station explicitly.
5. **Test stability.** A [buckling search](../user-guide/stability.md)
   repeats equilibrium along a path and tests more circumferential orders.
   Keep a tested bound, a bracketed loss and an unresolved search separate.

The dependency checks in `tests/test_shell_architecture.py` include imports
inside functions. The drawing, element and system layers must remain acyclic.
The exceptions in `tests/data/shell-debt.txt` track existing dependencies and
functions above a McCabe complexity of 15. Remove the corresponding entry
when a dependency disappears or the function becomes simpler.
