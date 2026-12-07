from typing import Union

from mat3ra.esse.models.materials_category_components.entities.reusable.three_dimensional.supercell import (
    SupercellConfigurationSchema,
)
from mat3ra.made.material import Material

from ..... import MaterialWithBuildMetadata
from ...base_builder import BaseConfigurationPydantic


class SupercellConfiguration(SupercellConfigurationSchema, BaseConfigurationPydantic):
    """
    A supercell of crystal, matrix giving its lattice vectors in those of crystal.
    """

    type: str = "SupercellConfiguration"
    crystal: Union[Material, MaterialWithBuildMetadata]
