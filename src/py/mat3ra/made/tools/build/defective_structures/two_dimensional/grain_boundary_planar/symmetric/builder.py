import numpy as np
from mat3ra.made.material import Material

from ......analyze.utils import minimum_image_distances
from ......build_components import MaterialWithBuildMetadata
from ......build_components.entities.reusable.three_dimensional.mirror_stack.builder import MirrorStackBuilder
from ......modify import filter_by_ids
from .configuration import SymmetricGrainBoundaryPlanarConfiguration

# Atoms closer than this fraction of the crystal's nearest-neighbour distance are one atom that the mirror put on both
# sides of a boundary: no two real atoms are that close, and the copies of a split atom are much closer.
MERGE_DISTANCE_FRACTION = 0.7


class SymmetricGrainBoundaryPlanarBuilder(MirrorStackBuilder):
    """
    Builds a symmetric tilt grain boundary in a cubic crystal such as Cu: a supercell and its mirror image, stacked
    along x through atomic planes.

    Each pair of atoms split by a boundary is merged at its midpoint, on the boundary plane.
    """

    _ConfigurationType = SymmetricGrainBoundaryPlanarConfiguration

    @property
    def name_suffix(self) -> str:
        """
        Appended to the crystal's name.
        """
        return "Symmetric Grain Boundary"

    @staticmethod
    def get_minimum_image_distances(material: Material) -> np.ndarray:
        """
        The distance between every two atoms, each to the nearest periodic copy, in Angstrom.
        """
        crystal_material = material.clone()
        crystal_material.to_crystal()
        coordinates = np.array(crystal_material.basis.coordinates.values)
        return minimum_image_distances(coordinates, np.array(crystal_material.lattice.vector_arrays))

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: SymmetricGrainBoundaryPlanarConfiguration
    ) -> MaterialWithBuildMetadata:
        """
        The stacked grains, each pair of atoms closer than MERGE_DISTANCE_FRACTION × the crystal's nearest-neighbour
        distance replaced by one atom at its midpoint.
        """
        grains = super()._stack_grains(grain, mirrored_grain, configuration)
        grains.to_crystal()
        coordinates = np.array(grains.basis.coordinates.values)
        grain_distances = self.get_minimum_image_distances(grain)
        merge_distance = MERGE_DISTANCE_FRACTION * grain_distances[np.triu_indices(len(grain_distances), k=1)].min()
        pairs = np.argwhere(np.triu(self.get_minimum_image_distances(grains) < merge_distance, k=1))
        for first, second in pairs:
            # Half the separation to the nearest periodic copy, in crystal coordinates.
            separation = coordinates[second] - coordinates[first]
            coordinates[first] += (separation - np.round(separation)) / 2
        grains.set_coordinates(coordinates.tolist())
        return filter_by_ids(
            grains, [grains.basis.elements.ids[second] for _, second in pairs], invert=True, reset_ids=True
        )
