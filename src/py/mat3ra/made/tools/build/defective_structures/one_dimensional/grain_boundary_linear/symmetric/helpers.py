from typing import List, Optional, Union

from mat3ra.esse.models.materials_category.defective_structures.one_dimensional.grain_boundary_linear.symmetric import (
    GrainBoundaryHomoBondsEnum,
)
from mat3ra.made.material import Material

from ......analyze.interface.grain_boundary import SymmetricGrainBoundaryLinearAnalyzer
from ......build_components import MaterialWithBuildMetadata
from .analyzer import SymmetricGrainBoundaryLinearSlideAnalyzer
from .builder import SymmetricGrainBoundaryLinearBuilder


def create_grain_boundary_linear_symmetric(
    material: Union[Material, MaterialWithBuildMetadata],
    boundary_vector: Optional[List[int]] = None,
    target_angle: Optional[float] = None,
    match_id: int = 0,
    core: str = "5|7",
    homo_bonds: Union[GrainBoundaryHomoBondsEnum, str] = GrainBoundaryHomoBondsEnum.alternating,
    number_of_periods_across: Optional[int] = None,
) -> MaterialWithBuildMetadata:
    """
    Create a symmetric tilt grain boundary (n,m)|(m,n) in a hexagonal layer: grain 2 is the mirror image of grain 1, in
    a periodic cell with two lines, rebuilt at the lines into the requested core. Ophus et al., PRB 92, 205402 (2015).

    Args:
        material: The hexagonal layer.
        boundary_vector: (n,m) in the chiral basis; if None, found from target_angle.
        target_angle, match_id: See SymmetricGrainBoundaryLinearAnalyzer; match_id picks one of its vectors, by Σ.
        core: The defect ring sizes at the lines, e.g. "5|7", "4|8"; how many of each is the builder's.
        homo_bonds: "alternating" (both kinds at each line) or "polar" (B–B at one line, N–N at the other).
        number_of_periods_across: Repeats of the grain across the line; None for the fewest that leave atoms beyond
            the rebuilt bands.
    """
    analyzer = SymmetricGrainBoundaryLinearAnalyzer(layer=material, target_angle=target_angle)
    boundary_vector = boundary_vector or analyzer.match_holders[match_id].boundary
    slide_analyzer = SymmetricGrainBoundaryLinearSlideAnalyzer(
        layer=material,
        boundary_vector=boundary_vector,
        core=core,
        homo_bonds=homo_bonds,
        number_of_periods_across=number_of_periods_across,
    )
    return SymmetricGrainBoundaryLinearBuilder().get_material(slide_analyzer.configuration)
