import numpy as np
from mat3ra.made.material import Material

from ......analyze.utils import minimum_image_distances
from ......build_components import MaterialWithBuildMetadata
from ......build_components.entities.reusable.three_dimensional.mirror_stack.builder import MirrorStackBuilder
from ......modify import filter_by_ids
from .configuration import SymmetricGrainBoundaryPlanarConfiguration

# Atoms closer than this fraction of the nearest-neighbour distance are one atom split by the mirror.
MERGE_DISTANCE_FRACTION = 0.7


def get_minimum_image_distances(material: Material) -> np.ndarray:
    crystal_material = material.clone()
    crystal_material.to_crystal()
    coordinates = np.array(crystal_material.basis.coordinates.values)
    return minimum_image_distances(coordinates, np.array(crystal_material.lattice.vector_arrays))


class SymmetricGrainBoundaryPlanarBuilder(MirrorStackBuilder):
    """
    A supercell of a cubic crystal and its mirror image, stacked along x through atomic planes; each pair of atoms
    split by a boundary is merged at its midpoint, on the boundary plane.
    """

    _ConfigurationType = SymmetricGrainBoundaryPlanarConfiguration

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: SymmetricGrainBoundaryPlanarConfiguration
    ) -> MaterialWithBuildMetadata:
        grains = super()._stack_grains(grain, mirrored_grain, configuration)
        grains.to_crystal()
        coordinates = np.array(grains.basis.coordinates.values)
        grain_distances = get_minimum_image_distances(grain)
        merge_distance = MERGE_DISTANCE_FRACTION * grain_distances[np.triu_indices(len(grain_distances), k=1)].min()
        pairs = np.argwhere(np.triu(get_minimum_image_distances(grains) < merge_distance, k=1))
        for first, second in pairs:
            separation = coordinates[second] - coordinates[first]
            coordinates[first] += (separation - np.round(separation)) / 2
        grains.set_coordinates(coordinates.tolist())
        return filter_by_ids(
            grains, [grains.basis.elements.ids[second] for _, second in pairs], invert=True, reset_ids=True
        )

    def _update_material_name(
        self, material: MaterialWithBuildMetadata, configuration: SymmetricGrainBoundaryPlanarConfiguration
    ) -> MaterialWithBuildMetadata:
        material.name = f"{material.name}, Symmetric Grain Boundary"
        return material
