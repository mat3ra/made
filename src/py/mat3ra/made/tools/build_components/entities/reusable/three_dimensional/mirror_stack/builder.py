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
    Stacks two grains of one crystal side by side along configuration.direction: a supercell and its mirror image,
    then the vacuum, if any.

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
        The supercell of the crystal and its mirror image, stacked (_stack_grains), then the vacuum, if any.
        """
        supercell_configuration, vacuum_configuration = configuration.stack_components
        grain = supercell(configuration.crystal, unwrap(supercell_configuration.supercell_matrix))
        grains = self._stack_grains(grain, mirror(grain, configuration.mirror_axis), configuration)
        vacuum = VacuumBuilder().get_material(vacuum_configuration.model_copy(update={"crystal": grains}))
        return grains if vacuum is None else stack_two_materials(grains, vacuum, configuration.direction)

    def _update_material_name(
        self, material: MaterialWithBuildMetadata, configuration: MirrorStackConfiguration
    ) -> MaterialWithBuildMetadata:
        """
        The crystal's name followed by "Symmetric Grain Boundary".
        """
        material.name = f"{material.name}, Symmetric Grain Boundary"
        return material
