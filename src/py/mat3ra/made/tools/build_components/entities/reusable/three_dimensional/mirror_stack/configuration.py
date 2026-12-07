from typing import Tuple

from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from mat3ra.esse.models.materials_category_components.entities.reusable.three_dimensional.mirror_stack_configuration import (  # noqa: E501
    MirrorStackConfigurationSchema,
)

from ......build.compound_pristine_structures.two_dimensional.interface import InterfaceConfiguration
from ....core.two_dimensional.vacuum.configuration import VacuumConfiguration
from ..mirrored_supercell.configuration import MirroredSupercellConfiguration
from ..supercell.configuration import SupercellConfiguration


class MirrorStackConfiguration(InterfaceConfiguration, MirrorStackConfigurationSchema):
    """
    Two grains of one crystal and the vacuum, stacked along direction: a supercell, a mirrored supercell, a vacuum.
    """

    type: str = "MirrorStackConfiguration"
    stack_components: Tuple[  # type: ignore[assignment]
        SupercellConfiguration, MirroredSupercellConfiguration, VacuumConfiguration
    ]
    direction: AxisEnum = AxisEnum.x
