# fmt: off
from mat3ra.esse.models.materials_category.defective_structures.one_dimensional.\
    grain_boundary_linear.symmetric import (
    SymmetricGrainBoundaryLinearConfigurationSchema,
)

from ......build_components.entities.reusable.three_dimensional.mirror_stack.configuration import\
    MirrorStackConfiguration


class SymmetricGrainBoundaryLinearConfiguration(
    MirrorStackConfiguration, SymmetricGrainBoundaryLinearConfigurationSchema
):
    """
    A 2D layer and its mirror image stacked across the boundary line, grain 2 slid along it by xy_shift.
    """

    type: str = "SymmetricGrainBoundaryLinearConfiguration"
