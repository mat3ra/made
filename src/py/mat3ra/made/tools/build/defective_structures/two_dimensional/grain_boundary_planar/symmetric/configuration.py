# fmt: off
from mat3ra.esse.models.materials_category.defective_structures.two_dimensional.\
    grain_boundary_planar.symmetric import (
    SymmetricGrainBoundaryPlanarConfigurationSchema,
)

from ......build_components.entities.reusable.three_dimensional.mirror_stack.configuration import\
    MirrorStackConfiguration


class SymmetricGrainBoundaryPlanarConfiguration(
    MirrorStackConfiguration, SymmetricGrainBoundaryPlanarConfigurationSchema
):
    """
    A supercell of a cubic crystal and its mirror image stacked across the boundary plane.
    """

    type: str = "SymmetricGrainBoundaryPlanarConfiguration"
