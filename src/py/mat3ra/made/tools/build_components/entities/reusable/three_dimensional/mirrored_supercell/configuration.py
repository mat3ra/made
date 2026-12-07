from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from mat3ra.esse.models.materials_category_components.entities.reusable.three_dimensional.mirrored_supercell import (
    MirroredSupercellConfigurationSchema,
)

from ..supercell.configuration import SupercellConfiguration


class MirroredSupercellConfiguration(SupercellConfiguration, MirroredSupercellConfigurationSchema):
    """
    A supercell of crystal reflected along mirror_axis: the crystal coordinate along that lattice vector is reversed.
    """

    type: str = "MirroredSupercellConfiguration"
    mirror_axis: AxisEnum
