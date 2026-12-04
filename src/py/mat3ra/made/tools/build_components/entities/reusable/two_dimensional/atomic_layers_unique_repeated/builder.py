from typing import Type

import numpy as np

from .......lattice import PRECISION
from ......analyze import BaseMaterialAnalyzer
from ......modify import translate_by_vector, wrap_to_unit_cell
from ......operations.core.unary import supercell, translate
from ..... import MaterialWithBuildMetadata
from ....auxiliary.two_dimensional.miller_indices import MillerIndices
from ..crystal_lattice_planes.builder import CrystalLatticePlanesBuilder
from .configuration import AtomicLayersUniqueRepeatedConfiguration

ROTATION_180_ABOUT_X_PLUS_Z = np.array([[0, 0, 1], [0, -1, 0], [1, 0, 0]])
INTEGER_ENTRY_TOLERANCE = 10 ** -PRECISION["latticeLengths"]


class AtomicLayersUniqueRepeatedBuilder(CrystalLatticePlanesBuilder):
    _ConfigurationType: Type[AtomicLayersUniqueRepeatedConfiguration] = AtomicLayersUniqueRepeatedConfiguration

    def _generate(self, configuration: AtomicLayersUniqueRepeatedConfiguration) -> MaterialWithBuildMetadata:
        crystal_lattice_planes_material = super()._generate(configuration)

        crystal_lattice_planes_material_analyzer = self.get_analyzer(configuration)

        if configuration.termination_top is not None:
            termination = configuration.termination_top
            should_rotate = False
        elif configuration.termination_bottom is not None:
            termination = configuration.termination_bottom
            should_rotate = True
        else:
            raise ValueError(
                "Either termination_top or termination_bottom is required for AtomicLayersUniqueRepeatedBuilder"
            )

        translation_vector = (
            crystal_lattice_planes_material_analyzer.get_translation_vector_for_termination_without_vacuum(termination)
        )
        material_translated = translate(crystal_lattice_planes_material, translation_vector)
        material_translated_wrapped = wrap_to_unit_cell(material_translated)

        if should_rotate:
            material_translated_wrapped = self._flip_about_x_plus_z(material_translated_wrapped)
        material_translated_wrapped_layered = supercell(
            material_translated_wrapped, [[1, 0, 0], [0, 1, 0], [0, 0, configuration.number_of_repetitions]]
        )
        return material_translated_wrapped_layered

    @staticmethod
    def _flip_about_x_plus_z(material: MaterialWithBuildMetadata) -> MaterialWithBuildMetadata:
        """
        Rotate the material by 180 degrees about the [1, 0, 1] axis through the cell centre, as a crystal operator.

        Rotation about [1, 0, 0] yields the same material, due to the symmetry of the unit cell; rotation about X and
        Z simultaneously gives the mirroring effect, (x, y, z) -> (z, -y, x) in the Cartesian frame of the cell.
        Only the entries within the lattice-length precision of an integer are snapped to it: on a cell the rotation
        maps onto itself the operator is integer, so exact crystal sites such as 0.5 stay 0.5 despite the rounded
        lattice. On any other cell the real-valued operator is kept, which is the result of a Cartesian rotation.
        The shift 0.5 * (1 - 1 * operator) puts the rotation centre at the cell centre, f' = f * operator + shift.
        """
        material = material.clone()
        vectors = np.array(material.lattice.vector_arrays)
        operator = vectors @ ROTATION_180_ABOUT_X_PLUS_Z.T @ np.linalg.inv(vectors)
        operator = np.where(
            np.isclose(operator, np.rint(operator), atol=INTEGER_ENTRY_TOLERANCE), np.rint(operator), operator
        )
        material.basis.transform_by_matrix(operator.tolist())
        centre_shift = 0.5 * (np.ones(3) - np.ones(3) @ operator)
        return wrap_to_unit_cell(translate_by_vector(material, centre_shift.tolist()))

    def _update_material_name(
        self, material: MaterialWithBuildMetadata, configuration: AtomicLayersUniqueRepeatedConfiguration
    ) -> MaterialWithBuildMetadata:
        material_analyzer = BaseMaterialAnalyzer(material=material)
        material.formula = material_analyzer.formula
        miller_indices_str = str(MillerIndices(root=configuration.miller_indices))

        if configuration.termination_top is not None:
            termination_str = f"termination {configuration.termination_top}"
        elif configuration.termination_bottom is not None:
            termination_str = f"bottom termination {configuration.termination_bottom}"
        else:
            termination_str = ""

        new_name = f"{material.formula}{miller_indices_str}, {termination_str}"
        material.name = new_name
        return material
