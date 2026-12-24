# Cells and Sections API

## Physical walls and section loads

::: tensyl.walls
    options:
      members:
        - Skin
        - Ribs
        - Orthogrid
        - prepare
        - PreparedSection
        - SectionState
        - MemberResponse
        - LoadSplit

::: tensyl.walls.state.principal_stresses

::: tensyl.walls.state.von_mises

## Thin-wall sections

::: tensyl.sections
    options:
      show_source: false
      members:
        - BeamProfile
        - BeamSection
        - ThinWallSegment
        - SectionProperties
        - ThinWallSection
        - LaminatedWallSegment
        - LaminatedThinWallSection
        - thin_wall_section
        - blade_section
        - tee_section
        - zee_section
        - channel_section
        - hat_section

::: tensyl.cells
    options:
      show_source: false
      members:
        - BeamMember
        - CellNode
        - CellEdge
        - CanonicalUnitCell
        - StiffenerFamily
        - stiffener_family_cell
        - graph_unit_cell
        - check_cell_geometry
        - unidirectional_cell
        - orthogrid_cell
        - braced_orthogrid_cell
        - equilateral_isogrid_cell
        - isosceles_triangle_grid_cell
        - kagome_cell
        - hexagonal_grid_cell
        - regular_hexagonal_grid_cell
        - star_cell
        - equilateral_star_cell
        - sandwich_hexagonal_core_cell
        - sandwich_orthogrid_core_cell
        - sandwich_star_core_cell

## Orthogrid design populations

::: tensyl.walls.sweep
    options:
      members:
        - OrthogridSweep
        - SweepResponse
