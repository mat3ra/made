from mat3ra.made.material import Material

from ......build.compound_pristine_structures.two_dimensional.interface import (
    InterfaceBuilder,
    InterfaceBuilderParameters,
)
from ......operations.core.binary import stack_two_materials
from ......operations.core.unary import mirror, supercell
from ......utils import unwrap
from ..... import MaterialWithBuildMetadata
from ....core.two_dimensional.vacuum.builder import VacuumBuilder
from .configuration import MirrorStackConfiguration


class MirrorStackBuilder(InterfaceBuilder):
    _ConfigurationType = MirrorStackConfiguration
    _DefaultBuildParameters = InterfaceBuilderParameters(make_primitive=False)

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: MirrorStackConfiguration
    ) -> MaterialWithBuildMetadata:
        # The interface's stack: grain = substrate (label 0), mirrored grain = film (label 1); vacuum comes after.
        return super()._generate(configuration.model_copy(update={"stack_components": [grain, mirrored_grain]}))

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

    @property
    def name_suffix(self) -> str:
        return "Mirror Stack"

    def _update_material_name(
        self, material: MaterialWithBuildMetadata, configuration: MirrorStackConfiguration
    ) -> MaterialWithBuildMetadata:
        material.name = f"{material.name}, {self.name_suffix}"
        return material
