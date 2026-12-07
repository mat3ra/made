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
    """
    Stacks two grains of one crystal side by side along x: a supercell and the mirror image of a supercell, then the
    vacuum, if any.

    The symmetric grain boundary builders extend it.
    """

    _ConfigurationType = MirrorStackConfiguration
    _DefaultBuildParameters = InterfaceBuilderParameters(make_primitive=False)

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: MirrorStackConfiguration
    ) -> MaterialWithBuildMetadata:
        """
        The two grains side by side along configuration.direction, stacked by the interface builder: grain as the
        substrate (label 0), mirrored grain as the film (label 1).

        Subclasses override it to rebuild the boundary.
        """
        return super()._generate(configuration.model_copy(update={"stack_components": [grain, mirrored_grain]}))

    def _generate(self, configuration: MirrorStackConfiguration) -> MaterialWithBuildMetadata:
        """
        The supercell of the first component, the mirrored supercell of the second, stacked (_stack_grains), then the
        vacuum of the third, if any.
        """
        grain_configuration, mirrored_grain_configuration, vacuum_configuration = configuration.stack_components
        grain = supercell(grain_configuration.crystal, unwrap(grain_configuration.matrix))
        mirrored_grain_supercell = supercell(
            mirrored_grain_configuration.crystal, unwrap(mirrored_grain_configuration.matrix)
        )
        mirrored_grain = mirror(mirrored_grain_supercell, mirrored_grain_configuration.mirror_axis)
        grains = self._stack_grains(grain, mirrored_grain, configuration)
        vacuum = VacuumBuilder().get_material(vacuum_configuration.model_copy(update={"crystal": grains}))
        return grains if vacuum is None else stack_two_materials(grains, vacuum, configuration.direction)

    @property
    def name_suffix(self) -> str:
        """
        Appended to the crystal's name.
        """
        return "Mirror Stack"

    def _update_material_name(
        self, material: MaterialWithBuildMetadata, configuration: MirrorStackConfiguration
    ) -> MaterialWithBuildMetadata:
        """
        The crystal's name followed by name_suffix.
        """
        material.name = f"{material.name}, {self.name_suffix}"
        return material
