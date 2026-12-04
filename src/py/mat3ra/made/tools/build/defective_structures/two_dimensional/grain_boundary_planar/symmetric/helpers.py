from typing import List, Optional, Union

from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from mat3ra.esse.models.materials_category_components.entities.reusable.three_dimensional.supercell import (
    SupercellConfigurationSchema,
)
from mat3ra.made.material import Material

from ......analyze.interface.grain_boundary import SymmetricGrainBoundaryPlanarAnalyzer
from ......build_components import MaterialWithBuildMetadata
from ......build_components.entities.core.two_dimensional.vacuum.configuration import VacuumConfiguration
from ......build_components.entities.reusable.three_dimensional.mirrored_supercell.configuration import (
    MirroredSupercellConfiguration,
)
from .builder import SymmetricGrainBoundaryPlanarBuilder
from .configuration import SymmetricGrainBoundaryPlanarConfiguration


def create_grain_boundary_planar_symmetric(
    crystal: Union[Material, MaterialWithBuildMetadata],
    boundary_plane: Optional[List[int]] = None,
    rotation_axis: Optional[List[int]] = None,
    target_angle: Optional[float] = None,
    match_id: int = 0,
    number_of_periods_across: int = 2,
    vacuum: float = 0.0,
) -> MaterialWithBuildMetadata:
    """
    Create a symmetric tilt grain boundary in a cubic crystal: grain 2 is the mirror image of grain 1 across the plane,
    in a periodic cell with two boundaries, or a slab if vacuum > 0.

    Args:
        crystal: The cubic crystal.
        boundary_plane: (hkl) in the conventional cubic cell; if None, found from rotation_axis and target_angle.
        rotation_axis: The tilt axis [uvw] in the plane; if None, the shortest lattice vector in the plane.
        target_angle, match_id: See SymmetricGrainBoundaryPlanarAnalyzer; match_id picks one of its planes, by Σ.
        number_of_periods_across: Repeats of the shortest lattice vector along the normal in each grain.
        vacuum: Vacuum along the normal, in Angstroms.
    """
    analyzer = SymmetricGrainBoundaryPlanarAnalyzer(
        crystal=crystal,
        rotation_axis=rotation_axis,
        target_angle=target_angle,
    )
    boundary_plane = boundary_plane or analyzer.match_holders[match_id].boundary
    matrix = analyzer.get_supercell_matrix(boundary_plane, number_of_periods_across)
    stack_components = (
        SupercellConfigurationSchema(crystal=crystal.to_dict(), matrix=matrix),
        MirroredSupercellConfiguration(crystal=crystal, matrix=matrix, mirror_axis=AxisEnum.x),
        VacuumConfiguration(size=vacuum, crystal=crystal, direction=AxisEnum.x),
    )
    configuration = SymmetricGrainBoundaryPlanarConfiguration(stack_components=stack_components)
    return SymmetricGrainBoundaryPlanarBuilder().get_material(configuration)
