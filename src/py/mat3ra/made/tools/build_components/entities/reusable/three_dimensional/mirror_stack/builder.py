import numpy as np
from mat3ra.made.material import Material
from mat3ra.made.utils import AXIS_TO_INDEX_MAP

from ......modify import translate_by_vector, wrap_to_unit_cell
from ......operations.core.binary import stack_two_materials
from ......operations.core.unary import mirror, supercell
from ......utils import unwrap
from ..... import MaterialWithBuildMetadata
from ....core.two_dimensional.vacuum.builder import VacuumBuilder
from ...base_builder import BaseSingleBuilder
from .configuration import MirrorStackConfiguration


class MirrorStackBuilder(BaseSingleBuilder):
    _ConfigurationType = MirrorStackConfiguration

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: MirrorStackConfiguration
    ) -> MaterialWithBuildMetadata:
        # xy_shift as the interface's: Cartesian, on the two axes other than the stacking direction.
        shift = np.insert(configuration.xy_shift, AXIS_TO_INDEX_MAP[configuration.direction.value], 0.0).tolist()
        shifted_grain = wrap_to_unit_cell(translate_by_vector(mirrored_grain, shift, use_cartesian_coordinates=True))
        return stack_two_materials(grain, shifted_grain, configuration.direction)

    def _generate(self, configuration: MirrorStackConfiguration) -> MaterialWithBuildMetadata:
        grain_configuration, mirrored_grain_configuration, vacuum_configuration = configuration.stack_components
        crystal = Material.create(grain_configuration.crystal.model_dump(mode="json", exclude_none=True))
        grain = supercell(crystal, unwrap(grain_configuration.matrix))
        mirrored_grain_supercell = supercell(
            mirrored_grain_configuration.crystal, unwrap(mirrored_grain_configuration.matrix)
        )
        mirrored_grain = mirror(mirrored_grain_supercell, mirrored_grain_configuration.mirror_axis)
        grains = self._stack_grains(grain, mirrored_grain, configuration)
        vacuum = VacuumBuilder().get_material(vacuum_configuration.model_copy(update={"crystal": grains}))
        return grains if vacuum is None else stack_two_materials(grains, vacuum, configuration.direction)

    def _update_material_name(
        self, material: MaterialWithBuildMetadata, configuration: MirrorStackConfiguration
    ) -> MaterialWithBuildMetadata:
        material.name = f"{material.name}, Symmetric Grain Boundary"
        return material
