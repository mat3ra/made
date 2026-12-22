from typing import Tuple, Union

from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from mat3ra.esse.models.materials_category_components.entities.reusable.three_dimensional.mirror_stack_configuration import (  # noqa: E501
    MirrorStackConfigurationSchema,
)
from mat3ra.made.material import Material

from ......build.compound_pristine_structures.two_dimensional.interface import InterfaceConfiguration
from ..... import MaterialWithBuildMetadata
from ....core.two_dimensional.vacuum.configuration import VacuumConfiguration
from ..supercell.configuration import SupercellConfiguration


class MirrorStackConfiguration(InterfaceConfiguration, MirrorStackConfigurationSchema):
    """
    A supercell of crystal and its mirror image across the plane of the two lattice vectors other than mirror_axis,
    stacked along direction, then the vacuum.
    """

    type: str = "MirrorStackConfiguration"
    crystal: Union[Material, MaterialWithBuildMetadata]
    stack_components: Tuple[SupercellConfiguration, VacuumConfiguration]  # type: ignore[assignment]
    mirror_axis: AxisEnum
    direction: AxisEnum = AxisEnum.x
