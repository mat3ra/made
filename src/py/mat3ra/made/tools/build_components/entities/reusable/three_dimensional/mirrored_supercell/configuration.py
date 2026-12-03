from typing import Union

from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from mat3ra.esse.models.materials_category_components.entities.reusable.three_dimensional.mirrored_supercell import (
    MirroredSupercellConfigurationSchema,
)
from mat3ra.made.material import Material

from ..... import MaterialWithBuildMetadata
from ...base_builder import BaseConfigurationPydantic


class MirroredSupercellConfiguration(MirroredSupercellConfigurationSchema, BaseConfigurationPydantic):
    type: str = "MirroredSupercellConfiguration"
    crystal: Union[Material, MaterialWithBuildMetadata]
    mirror_axis: AxisEnum
